#!/usr/bin/env bash
# run_model_bc.sh <B|C> [NPROC]
#
# Alternative first-level MODELS for the H1 white-matter question. Variant A only
# (the primary parameterisation); the registered model is untouched throughout.
#
#   A (registered, primary)  20 confound regressors, canonical HRF, no derivatives.
#   B  = A + a temporal derivative on every task EV.
#        Tests whether the response is DELAYED. White-matter BOLD is delayed ~1-2 s
#        and broader than grey-matter BOLD, so under a canonical-HRF-only model a
#        genuine WM response is UNDER-fit. If the WM effect strengthens under B, that
#        is positive evidence it is neural. cope1 keeps its registered weights exactly
#        — derivatives are modelled but never contrasted.
#   C  = A + fMRIPrep's mean `white_matter` regressor (21 total).
#        The "assume it is noise" arm. Removes the WM signal BY CONSTRUCTION, so it
#        cannot itself show whether the signal was neural — it quantifies how much of
#        H1 Suicide>Neutral depends on WM signal at all.
#
# B vs C is the experiment. Running only C would answer the question in the most
# self-fulfilling way available.
#
# Both are SENSITIVITY analyses. Nothing here replaces the registered model, and
# nothing writes into fsl_results/ or group/.
#
# Outputs: fsl_results_model<M>/A/...   group_model<M>/A/...
set -uo pipefail
M="${1:?usage: run_model_bc.sh <B|C> [NPROC]}"
NPROC="${2:-10}"                     # RAM-bound, not core-bound — see memory/handoff
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
MINDLOCK_ROOT="${MINDLOCK_ROOT:-/media/normega/BigStore/Mindlock}"
export MINDLOCK_ROOT

case "$M" in
  B) export FSF_EXTRA="--deriv"
     export CONFROOT="$MINDLOCK_ROOT/FSL/confounds" ;;
  C) export FSF_EXTRA=""
     export CONFROOT="$MINDLOCK_ROOT/FSL/confounds_wm" ;;
  *) echo "model must be B or C" >&2; exit 1 ;;
esac
export RESROOT_BASE="$MINDLOCK_ROOT/fsl_results_model$M"
export GROUPBASE="$MINDLOCK_ROOT/group_model$M"
export WORKROOT="${WORKROOT:-/tmp/featwork_model$M}"   # NVMe scratch
mkdir -p "$RESROOT_BASE" "$GROUPBASE" "$WORKROOT"

. "$SCRIPTDIR/config.sh"
echo "=============================================================="
echo " MODEL $M   $(date '+%F %T')"
echo "   confounds : $CONFROOT"
echo "   fsf extra : ${FSF_EXTRA:-<none>}"
echo "   results   : $RESROOT_BASE"
echo "   group     : $GROUPBASE"
echo "   work      : $WORKROOT   NPROC=$NPROC"
echo "=============================================================="
[ -d "$CONFROOT" ] || { echo "missing confound dir $CONFROOT (run make_wm_confounds.R?)" >&2; exit 1; }

# ── 1. first level, variant A only ────────────────────────────────────────────
echo "--- [1/3] first level ---"
NPROC="$NPROC" VARIANTS="A" bash "$SCRIPTDIR/batch_firstlevel.sh"
NF=$(find "$RESROOT_BASE/A" -name 'stats' -path '*_run-*.feat/*' -type d 2>/dev/null | wc -l)
echo "model $M: $NF run-level feats present"
[ "$NF" -ge 200 ] || { echo "too few first levels ($NF) — stopping before FE" >&2; exit 1; }

# ── 2. within-subject fixed effects ───────────────────────────────────────────
echo "--- [2/3] within-subject FE ---"
for d in "$RESROOT_BASE"/A/sub-*; do
  [ -d "$d" ] || continue
  bash "$SCRIPTDIR/within_subject_fe.sh" "$(basename "$d")" A
done | grep -vc '^SKIP' | xargs -I{} echo "  FE steps run: {}"

# ── 3. group: H1 (cope1) and H2 (cope2) only ──────────────────────────────────
# Deliberately NOT the full 17-test sweep: the question is about H1, and H2 is
# included only to confirm the headline confirmatory result is unaffected.
echo "--- [3/3] group (H1, H2) ---"
FEBASE="$RESROOT_BASE/A"; GROUP="$GROUPBASE/A"; mkdir -p "$GROUP"
mapfile -t SUBS < <(for d in "$FEBASE"/sub-*; do s=$(basename "$d"); \
  [ -f "$d/fe/cope1.feat/cope1.nii.gz" ] && echo "$s"; done | sort)
echo "  ${#SUBS[@]} subjects with FE copes"
[ "${#SUBS[@]}" -lt 40 ] && { echo "too few subjects (${#SUBS[@]})" >&2; exit 1; }

GMASK="$GROUP/group_mask.nii.gz"
cp "$FEBASE/${SUBS[0]}/fe/mask.nii.gz" "$GMASK"
for s in "${SUBS[@]}"; do fslmaths "$GMASK" -mul "$FEBASE/$s/fe/mask.nii.gz" "$GMASK"; done
fslmaths "$GMASK" -bin "$GMASK"
echo "  group mask: $(fslstats "$GMASK" -V | awk '{print $1}') voxels"

printf '%s\n' "${SUBS[@]}" > "$GROUP/design.keep"
run_one () {  # <test> <cope_idx>
  local test="$1" ci="$2" d="$GROUP/$1"; mkdir -p "$d"
  if [ -f "$d/${test}_tfce_corrp_tstat2.nii.gz" ]; then echo "  [$test] SKIP (exists)"; return; fi
  python3 "$SCRIPTDIR/build_group_design.py" --mode onesample --subjects "${SUBS[@]}" \
          --out "$d/design" >/dev/null
  local files=(); for s in "${SUBS[@]}"; do files+=("$FEBASE/$s/fe/cope${ci}.feat/cope1.nii.gz"); done
  fslmerge -t "$d/cope4d.nii.gz" "${files[@]}"
  echo "  [$test] $(date +%H:%M:%S) randomise cope$ci, N=${#SUBS[@]}"
  randomise -i "$d/cope4d.nii.gz" -o "$d/$test" -d "$d/design.mat" -t "$d/design.con" \
            -m "$GMASK" -T -n 5000 -x --uncorrp
}
run_one H1_SuiVsNeu 1
run_one H2_DecVsAnal 2

echo "=== MODEL $M DONE  $(date '+%F %T') -> $GROUPBASE ==="
