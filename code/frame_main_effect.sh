#!/usr/bin/env bash
# frame_main_effect.sh [A|B]
#
# SCREEN for the Decentered-vs-Analytic MAIN EFFECT on the maintenance blocks, collapsed
# over content. Unregistered, exploratory, and DELIBERATELY LESS SENSITIVE THAN THE REST
# OF THE PIPELINE — read the estimator note before quoting anything from it.
#
# WHY THE CONTRAST IS MISSING IN THE FIRST PLACE. None of the 13 first-level contrasts is
# a frame main effect. The imaging tests the content main effect (cope1 -> H1), the
# interaction (cope2 -> H2), the two simple effects and the four cells, but never "does
# Decentered differ from Analytic overall". The behavioural ratings put their strongest
# and cleanest effects exactly there (group/behavioural_ratings.txt, n = 55):
#
#   vividness  frame main effect  dz = +0.85  p = 5e-08   (Decentered MORE vivid)
#   distress   frame main effect  dz = -0.52  p = 3e-04   (Decentered LESS distressing)
#   ...and NEITHER rating shows an interaction (p = .27, .18).
#
# So the behavioural effect the design speaks to most loudly has no imaging counterpart,
# while the imaging headline (H2, an interaction) has no behavioural one.
#
# ================================ ESTIMATOR NOTE ================================
# The subject-level estimate here is the UNWEIGHTED MEAN across runs of the run-level
# frame contrast. That is NOT what the rest of the pipeline does, and the difference is
# not negligible.
#
# The obvious cheap route — combining the four fixed-effects CELL copes as
# (cope5 + cope6 - cope7 - cope8)/2 — is WRONG. FSL's fixed-effects stage is
# precision-weighted by each contrast's own varcope, so the weights differ per contrast
# and FE(a-b) != FE(a)-FE(b). Checked, not assumed: reconstructing cope2 that way misses
# the real FE cope2 by up to 229 units on a map whose range is ~1200.
#
# At the RUN level the same algebra is exact (max abs difference 2.4e-4 against cope2), so
# the frame contrast is computed there and then averaged. What is lost is the
# precision-weighting across runs. Measured cost, on contrasts where FE is available:
#
#   subject-level ROI means, FE vs unweighted mean:  r = 0.94 to 0.98
#   one-sample group t in the H2 cluster (cope2):    FE -7.02  vs  unweighted -5.90
#
# i.e. roughly 15% of t. So this screen is biased TOWARDS THE NULL relative to H1/H2, and
# a null here does not mean absence — it means this estimator did not find it.
#
# THE EXACT VERSION requires the contrast in design.con at the first level. It cannot be
# added after the fact: contrast_mgr is deprecated and needs stats/corrections.nii.gz,
# which this FEAT configuration never wrote, and the varcope for a new contrast is not
# recoverable from the existing 13 varcopes (the required off-diagonal terms of the
# covariance are underdetermined by them). Fold it into the next first-level re-run
# instead — it costs nothing extra there.
# ================================================================================
#
#   frame = (Maint_Sense_N + Maint_Sense_S - Maint_Judge_N - Maint_Judge_S) / 2
#         = (cope5 + cope6 - cope7 - cope8) / 2      at RUN level
#
# Sign follows cope2's convention (Maint_DecVsAnal_reactivity), so tstat1 = Decentered >
# Analytic in both and the two are directly comparable in direction.
#
# Reads : fsl_results/<V>/sub-*/<sub>_run-*.feat/stats/cope{5,6,7,8}.nii.gz
# Writes: group/<V>/Frame_DecVsAnal_screen/
set -uo pipefail
V="${1:-A}"
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
. "$SCRIPTDIR/config.sh"
NPERM="${NPERM:-5000}"
RES="$MINDLOCK_ROOT/fsl_results/$V"
GROUP="$MINDLOCK_ROOT/group/$V"
TEST="Frame_DecVsAnal_screen"
d="$GROUP/$TEST"
BUILD="$SCRIPTDIR/build_group_design.py"
T="${TMPDIR:-/tmp}/frame_$V.$$"
mkdir -p "$d" "$T"
trap 'rm -rf "$T"' EXIT

# Same silent-skip guard the rest of the pipeline uses — see HANDOFF "Two traps".
if [ -f "$d/${TEST}_tfce_corrp_tstat2.nii.gz" ]; then
  echo "[$TEST] SKIP (already two-tailed) — move $d aside to re-run"; exit 0
fi

mapfile -t SUBS < <(for s in "$RES"/sub-*; do
  b=$(basename "$s"); n=0
  for r in "$s"/${b}_run-*.feat; do
    ok=1; for c in 5 6 7 8; do [ -f "$r/stats/cope$c.nii.gz" ] || ok=0; done
    [ "$ok" = 1 ] && n=$((n+1))
  done
  [ "$n" -ge 3 ] && echo "$b"      # >=3 usable runs, matching the FE stage's tolerance
done | sort)
echo "== $TEST, variant $V: ${#SUBS[@]} subjects with >=3 usable runs"
[ "${#SUBS[@]}" -lt 40 ] && { echo "too few subjects (${#SUBS[@]})" >&2; exit 1; }

files=()
for s in "${SUBS[@]}"; do
  runs=("$RES/$s"/${s}_run-*.feat)
  fslmaths "${runs[0]}/stats/cope5.nii.gz" -mul 0 "$T/acc"
  n=0
  for r in "${runs[@]}"; do
    ok=1; for c in 5 6 7 8; do [ -f "$r/stats/cope$c.nii.gz" ] || ok=0; done
    [ "$ok" = 1 ] || continue
    fslmaths "$r/stats/cope5.nii.gz" -add "$r/stats/cope6.nii.gz" \
             -sub "$r/stats/cope7.nii.gz" -sub "$r/stats/cope8.nii.gz" -div 2 "$T/one"
    fslmaths "$T/acc" -add "$T/one" "$T/acc"; n=$((n+1))
  done
  fslmaths "$T/acc" -div "$n" "$T/$s"
  files+=("$T/$s.nii.gz")
done
fslmerge -t "$d/cope4d.nii.gz" "${files[@]}"

# Reuse the pipeline's group mask so the search volume matches H1/H2 exactly.
GMASK="$GROUP/group_mask.nii.gz"
[ -f "$GMASK" ] || { echo "no group mask at $GMASK — run group_analysis.sh first" >&2; exit 1; }
echo "   group mask: $(fslstats "$GMASK" -V | awk '{print $1}') voxels"

python3 "$BUILD" --mode onesample --subjects "${SUBS[@]}" --out "$d/design" >/dev/null
printf '%s\n' "${SUBS[@]}" > "$d/design.keep"

echo "   $(date '+%F %T') randomise one-sample, N=${#SUBS[@]}, $NPERM perms (TFCE, 2-tailed)"
randomise -i "$d/cope4d.nii.gz" -o "$d/$TEST" -d "$d/design.mat" -t "$d/design.con" \
          -m "$GMASK" -T -n "$NPERM" -x --uncorrp

THR=$(awk -v n="$NPERM" 'BEGIN{printf "%.6f", 0.95 + 0.5/n}')
echo "== $TEST DONE  $(date '+%F %T')"
for tail in 1 2; do
  f="$d/${TEST}_tfce_corrp_tstat${tail}.nii.gz"
  [ -f "$f" ] || continue
  n=$(fslmaths "$f" -thr "$THR" -bin "$T/s" && fslstats "$T/s" -V | awk '{print $1}')
  lab=$([ "$tail" = 1 ] && echo "Decentered > Analytic" || echo "Analytic > Decentered")
  printf "   tstat%s  %-24s %7s voxels  (corrp > %s)\n" "$tail" "$lab" "$n" "$THR"
done
echo "   -> $d"
echo "   REMINDER: screen only, ~15% less sensitive than FE. A null here is not absence."
