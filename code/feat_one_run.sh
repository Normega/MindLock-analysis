#!/usr/bin/env bash
# feat_one_run.sh <sub-XXX> <run-N> <variant A|B>  — one first-level FEAT run (native Linux).
# Idempotent (skips if cope1 exists). Computes in WORKROOT then mv to fsl_results.
set -uo pipefail
SUB="$1"; RUN="$2"; VARIANT="$3"
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
. "$SCRIPTDIR/config.sh"

EVDIR="$EVROOT/$SUB"
CONF="$CONFROOT/$SUB/${SUB}_${RUN}_confounds.txt"
RESROOT="$RESROOT_BASE/$VARIANT/$SUB"
FINAL="$RESROOT/${SUB}_${RUN}.feat"
mkdir -p "$RESROOT" "$LOGDIR"
LOG="$LOGDIR/${VARIANT}_${SUB}_${RUN}.log"

[ -f "$FINAL/stats/cope1.nii.gz" ] && { echo "SKIP  $VARIANT $SUB $RUN"; exit 0; }

# deliberate QC exclusions (applies to both variants) — see FSL/exclusions.txt
EXCLFILE="$MINDLOCK_ROOT/FSL/exclusions.txt"
if [ -f "$EXCLFILE" ] && grep -qE "^${SUB}[[:space:]]+${RUN}([[:space:]]|$)" "$EXCLFILE"; then
  echo "EXCL  $VARIANT $SUB $RUN (QC exclusion)"; exit 0
fi

runnum=$((10#${RUN#run-}))
BOLD=$(find "$FP/$SUB" \( \
    -name "${SUB}_ses-1_task-IMAGEN_run-${runnum}_space-MNI152NLin2009cAsym_desc-preproc_bold.nii.gz" -o \
    -name "${SUB}_ses-1_task-IMAGEN_run-0${runnum}_space-MNI152NLin2009cAsym_desc-preproc_bold.nii.gz" \) \
    2>/dev/null | head -1)
[ -z "$BOLD" ]  && { echo "NOBOLD $VARIANT $SUB $RUN"; exit 0; }
[ ! -f "$CONF" ] && { echo "NOCONF $VARIANT $SUB $RUN"; exit 0; }
keyEV="$EVDIR/${SUB}_${RUN}_Maint_Sense_S.txt"
[ "$VARIANT" = "B" ] && keyEV="$EVDIR/${SUB}_${RUN}_GenMaint_Sense_S.txt"
[ ! -f "$keyEV" ]    && { echo "NOEV  $VARIANT $SUB $RUN"; exit 0; }

NPTS=$(fslval "$BOLD" dim4 | tr -d '[:space:]')

WORK="$WORKROOT/${VARIANT}/${SUB}"; mkdir -p "$WORK"
LOUT="$WORK/${SUB}_${RUN}"; FSF="$WORK/${SUB}_${RUN}.fsf"
# shellcheck disable=SC2086 -- FSF_EXTRA is a deliberate word-split flag list ("" by default)
python3 "$GEN" --sub "$SUB" --run "$RUN" --variant "$VARIANT" \
  --bold "$BOLD" --npts "$NPTS" --evdir "$EVDIR" --conf "$CONF" \
  --outdir "$LOUT" --fsldir "$FSLDIR" $FSF_EXTRA > "$FSF" 2>"$LOG"

rm -rf "$LOUT.feat"
feat "$FSF" >>"$LOG" 2>&1; rc=$?
[ -f "$LOUT.feat/stats/cope1.nii.gz" ] || { echo "FAIL  $VARIANT $SUB $RUN (rc=$rc, see $LOG)"; exit 1; }

rm -f "$LOUT.feat/filtered_func_data.nii.gz" "$LOUT.feat/stats/res4d.nii.gz" 2>/dev/null
rm -rf "$FINAL"; mv "$LOUT.feat" "$FINAL"; rm -f "$FSF"
echo "OK    $VARIANT $SUB $RUN"
