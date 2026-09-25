#!/usr/bin/env bash
# verify_integrity.sh [dir]
# gzip -t every .nii.gz under <dir> (default = fMRIPrep root from config.sh) and report
# any corrupt files. The sub-011 run-4 failure was a corrupt gzip introduced in transfer/
# storage (full-size file, mangled bytes) that read as blank volumes and crashed FEAT's
# SUSAN. Run this on any freshly delivered fMRIPrep bundle BEFORE launching the batch.
set -uo pipefail
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
. "$SCRIPTDIR/config.sh"
ROOT="${1:-$FP}"
NPROC="${NPROC:-8}"

TOTAL=$(find "$ROOT" -name '*.nii.gz' | wc -l)
echo "$(date '+%F %T')  Integrity sweep: $TOTAL .nii.gz under $ROOT (NPROC=$NPROC)"
BAD=$(find "$ROOT" -name '*.nii.gz' -print0 \
  | xargs -0 -P"$NPROC" -I{} bash -c 'gzip -t "$1" 2>/dev/null || echo "CORRUPT  $1"' _ {})

if [ -n "$BAD" ]; then
  echo "$BAD"
  echo "RESULT: $(printf '%s\n' "$BAD" | grep -c CORRUPT) / $TOTAL CORRUPT — do NOT process until fixed"
  exit 1
fi
echo "RESULT: all $TOTAL OK"
