#!/usr/bin/env bash
# h1_imagery_covariate.sh [VARIANT...]        (NPERM=5000 via env)
#
# EXPLORATORY (NOT pre-registered): does the ACTION CONTENT of a participant's
# suicidal imagery moderate the H1 Suicide>Neutral response?
#
# Covariate: clinician 3-point rating of the SUICIDAL imagery only
#   1 = clear action sequence, including motor movement
#   2 = somewhat iconic, some movement
#   3 = clearly iconic, "still", no sequence or motor movement
# Entered as a linear (continuous) z-scored regressor alongside an intercept,
# exactly like the pre-registered H3 covariates.
#
# NOTE THE SIGN. The scale runs backwards relative to the construct, so:
#   tstat1  imagery_more_iconic -> cope1 INCREASES as imagery becomes more static
#   tstat2  imagery_more_motor  -> cope1 INCREASES as imagery becomes more motoric
# The sensorimotor prediction (action imagery -> more sensorimotor involvement) is
# tstat2. Do not read tstat1 as "the motor effect".
#
# Runs on cope1 (Maint_Suicide_vs_Neutral) of the REGISTERED first-level model.
# Writes only to group/<V>/H1_imagery_action/ — touches no registered output, and
# is independent of the model B/C sensitivity batch.
set -uo pipefail
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
. "$SCRIPTDIR/config.sh"

NPERM="${NPERM:-5000}"
if [ $# -gt 0 ]; then VARIANTS=("$@"); else VARIANTS=(A B); fi
COVCSV="$MINDLOCK_ROOT/repo/Data/imagery_ratings.csv"
BUILD="$SCRIPTDIR/build_group_design.py"
[ -f "$COVCSV" ] || { echo "missing $COVCSV" >&2; exit 1; }

for VARIANT in "${VARIANTS[@]}"; do
  FEBASE="$RESROOT_BASE/$VARIANT"
  GROUP="${GROUPBASE:-$MINDLOCK_ROOT/group}/$VARIANT"
  TEST=H1_imagery_action
  d="$GROUP/$TEST"; mkdir -p "$d"

  if [ -f "$d/${TEST}_tfce_corrp_tstat2.nii.gz" ]; then
    echo "[$VARIANT/$TEST] SKIP (exists) — move the dir aside to genuinely re-run"
    continue
  fi

  mapfile -t SUBS < <(for s in "$FEBASE"/sub-*; do b=$(basename "$s"); \
    [ -f "$s/fe/cope1.feat/cope1.nii.gz" ] && echo "$b"; done | sort)
  echo "[$VARIANT] ${#SUBS[@]} subjects with FE cope1"

  # Reuse the SAME group mask as the registered H1 test so the maps are directly
  # comparable. It is the intersection over all 55 subjects, not just the rated 46 —
  # deliberately: a mask that changes with the covariate's missingness would make
  # this map incomparable to the H1 result it is meant to explain.
  GMASK="$GROUP/group_mask.nii.gz"
  [ -f "$GMASK" ] || { echo "no group mask at $GMASK — run group_analysis.sh first" >&2; exit 1; }
  echo "[$VARIANT] group mask: $(fslstats "$GMASK" -V | awk '{print $1}') voxels (shared with registered H1)"

  mapfile -t KEEP < <(python3 "$BUILD" --mode covariate --covariate imagery \
                        --subjects "${SUBS[@]}" --out "$d/design" --csv "$COVCSV")
  kept=(${KEEP[0]})
  echo "[$VARIANT] N=${#kept[@]} after complete-case drop"
  printf '%s\n' "${kept[@]}" > "$d/subjects_used.txt"

  files=(); for s in "${kept[@]}"; do files+=("$FEBASE/$s/fe/cope1.feat/cope1.nii.gz"); done
  fslmerge -t "$d/cope4d.nii.gz" "${files[@]}"

  echo "[$VARIANT] $(date '+%F %H:%M') randomise cope1 x imagery, N=${#kept[@]}, $NPERM perms"
  randomise -i "$d/cope4d.nii.gz" -o "$d/$TEST" -d "$d/design.mat" -t "$d/design.con" \
            -m "$GMASK" -T -n "$NPERM" -x --uncorrp -D
  echo "[$VARIANT] done $(date '+%F %H:%M')"
done
echo "=== H1 imagery covariate complete ==="
