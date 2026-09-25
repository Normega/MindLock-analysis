#!/usr/bin/env bash
# frame_covariate.sh [A|B]
#
# Does a participant's BEHAVIOURAL response to the frame manipulation predict their
# NEURAL frame main effect?
#
# WHY THIS EXISTS. Reviewers of the Molecular Psychiatry draft observed that the
# behavioural signature — decentering lowering distress and raising vividness — is a MAIN
# EFFECT of frame with no content interaction, so it is not, on the ratings alone, a fact
# about suicidal imagery. This tests the brain-behaviour link the main effect implies: if
# the frame contrast in the brain is the neural counterpart of the frame effect in the
# ratings, participants who showed a larger behavioural shift should show a larger neural
# one.
#
# WHAT IT CANNOT DO. It cannot make the effect content-specific. A significant result
# would establish that the frame effect is a real, individually-varying phenomenon with a
# neural correlate; it would say nothing about whether the effect is specific to suicidal
# imagery. That question needs the interaction, which the ratings do not show.
#
# EXPECT A NULL, and read one carefully. Every between-participant test on subject-level
# BOLD in this study has been bounded by measurement reliability rather than by sample
# size (Supplement S2). The frame contrast's own between-participant reliability has never
# been estimated — it is not one of the 13 first-level copes, it was reconstructed post hoc
# by frame_main_effect_fe.sh — so a null here is uninterpretable until it is. Run
# code/reliability_icc.R logic on this contrast before drawing any inference from a null.
#
# Covariates (group/behav_covariates.csv, from make_behav_covariates.R):
#   d_frame  distress   Decentered - Analytic, collapsed over content (negative = benefit)
#   v_frame  vividness  Decentered - Analytic, collapsed over content (positive = more vivid)
#
# Reads : group/<V>/Frame_DecVsAnal/{cope4d.nii.gz,design.keep}, group/behav_covariates.csv
# Writes: group/<V>/FrameX_{d,v}frame/
set -uo pipefail
V="${1:-A}"
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
. "$SCRIPTDIR/config.sh"
NPERM="${NPERM:-5000}"
G="$MINDLOCK_ROOT/group/$V"
SRC="$G/Frame_DecVsAnal"
CSV="$MINDLOCK_ROOT/group/behav_covariates.csv"
[ -f "$SRC/cope4d.nii.gz" ] || { echo "no frame cope4d — run frame_main_effect_fe.sh first" >&2; exit 1; }
[ -f "$CSV" ] || { echo "no behav_covariates.csv — run make_behav_covariates.R first" >&2; exit 1; }
GMASK="$G/group_mask.nii.gz"

for COV in d_frame v_frame; do
  TEST="FrameX_${COV}"
  d="$G/$TEST"; mkdir -p "$d"
  if [ -f "$d/${TEST}_tfce_corrp_tstat2.nii.gz" ]; then
    echo "[$TEST] SKIP (already two-tailed) — move $d aside to re-run"; continue
  fi
  # The covariate builder drops subjects with no covariate row and emits the retained
  # list IN ROW ORDER. The 4D must be rebuilt in that order, not reused, or rows and
  # volumes silently disagree — the failure mode this pipeline has hit before.
  mapfile -t SUBS < "$SRC/design.keep"
  python3 "$SCRIPTDIR/build_group_design.py" --mode covariate --covariate "$COV" \
          --csv "$CSV" --subjects "${SUBS[@]}" --out "$d/design" >/dev/null || exit 1
  mapfile -t KEEP < "$d/design.keep"
  echo "== $TEST: ${#KEEP[@]} of ${#SUBS[@]} subjects retained"

  # Select the matching volumes from the frame 4D, in design.keep order.
  T="${TMPDIR:-/tmp}/framex_$$"; mkdir -p "$T"; vols=()
  for s in "${KEEP[@]}"; do
    idx=-1; for i in "${!SUBS[@]}"; do [ "${SUBS[$i]}" = "$s" ] && idx=$i && break; done
    [ "$idx" -lt 0 ] && { echo "  $s not in source 4D" >&2; exit 1; }
    fslroi "$SRC/cope4d.nii.gz" "$T/v$idx" "$idx" 1; vols+=("$T/v$idx")
  done
  fslmerge -t "$d/cope4d.nii.gz" "${vols[@]}"; rm -rf "$T"

  echo "   $(date '+%F %T') randomise, $NPERM perms, TFCE, two-tailed"
  randomise -i "$d/cope4d.nii.gz" -o "$d/$TEST" -d "$d/design.mat" -t "$d/design.con" \
            -m "$GMASK" -T -n "$NPERM" -x --uncorrp
  THR=$(awk -v n="$NPERM" 'BEGIN{printf "%.6f", 0.95 + 0.5/n}')
  for tail in 1 2; do
    f="$d/${TEST}_tfce_corrp_tstat${tail}.nii.gz"
    [ -f "$f" ] || continue
    n=$(fslmaths "$f" -thr "$THR" -bin "$T.s" && fslstats "$T.s" -V | awk '{print $1}')
    best=$(fslstats "$f" -R | awk '{printf "%.3f", 1-$2}')
    lab=$([ "$tail" = 1 ] && echo "positive slope" || echo "negative slope")
    printf "   tstat%s  %-16s %7s voxels   best p_corr = %s\n" "$tail" "$lab" "$n" "$best"
    rm -f "$T.s.nii.gz"
  done
done
