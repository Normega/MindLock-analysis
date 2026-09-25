#!/usr/bin/env bash
# batch_firstlevel.sh — fan out all first-level jobs (native Linux). Idempotent.
# Env: NPROC (default 8), VARIANTS (default "A B"). Run under tmux/nohup.
set -uo pipefail
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
. "$SCRIPTDIR/config.sh"

NPROC="${NPROC:-8}"
VARIANTS="${VARIANTS:-A B}"
WORKER="$SCRIPTDIR/feat_one_run.sh"
SUMMARY="$LOGDIR/batch_summary.log"
mkdir -p "$LOGDIR"

JOBS=$(mktemp)
for SUB in $(find "$FP" -maxdepth 1 -type d -name 'sub-*' -printf '%f\n' | sort); do
  while IFS= read -r BOLD; do
    [ -z "$BOLD" ] && continue
    rr=$(basename "$BOLD" | sed -E 's/.*_run-([0-9]+)_space.*/\1/'); rn=$((10#$rr)); RUN="run-$rn"
    for V in $VARIANTS; do echo "$SUB $RUN $V"; done
  done < <(find "$FP/$SUB" -name \
    "${SUB}_ses-1_task-IMAGEN_run-*_space-MNI152NLin2009cAsym_desc-preproc_bold.nii.gz" 2>/dev/null | sort)
done > "$JOBS"

echo "$(date '+%F %T')  Launching $(wc -l < "$JOBS") jobs, NPROC=$NPROC, variants=[$VARIANTS]" | tee -a "$SUMMARY"
xargs -P"$NPROC" -L1 bash "$WORKER" < "$JOBS" | tee -a "$SUMMARY"
echo "$(date '+%F %T')  Batch dispatch complete." | tee -a "$SUMMARY"
grep -Eho '^(OK|SKIP|FAIL|EXCL|NOBOLD|NOCONF|NOEV)' "$SUMMARY" | sort | uniq -c | tee -a "$SUMMARY"
rm -f "$JOBS"
