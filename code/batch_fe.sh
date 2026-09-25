#!/usr/bin/env bash
# batch_fe.sh — within-subject fixed-effects for ALL subjects, both variants.
# Idempotent (within_subject_fe.sh skips copes already done). Light compute
# (flameo), safe to fan out. Env: NPROC (default 8), VARIANTS (default "A B").
set -uo pipefail
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
. "$SCRIPTDIR/config.sh"
NPROC="${NPROC:-8}"
VARIANTS="${VARIANTS:-A B}"
SUMMARY="$LOGDIR/fe_summary.log"; mkdir -p "$LOGDIR"

JOBS=$(mktemp)
for V in $VARIANTS; do
  for d in "$RESROOT_BASE/$V"/sub-*; do
    [ -d "$d" ] || continue
    s=$(basename "$d")
    # only subjects with at least one completed run-level feat
    ls "$d"/${s}_run-*.feat/stats/cope1.nii.gz >/dev/null 2>&1 && echo "$s $V"
  done
done > "$JOBS"

echo "$(date '+%F %T')  FE for $(wc -l < "$JOBS") subject-variants, NPROC=$NPROC" | tee -a "$SUMMARY"
xargs -P"$NPROC" -L1 bash "$SCRIPTDIR/within_subject_fe.sh" < "$JOBS" | tee -a "$SUMMARY"
echo "$(date '+%F %T')  FE complete." | tee -a "$SUMMARY"
rm -f "$JOBS"
