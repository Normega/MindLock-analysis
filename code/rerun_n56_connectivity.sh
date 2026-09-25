#!/usr/bin/env bash
# rerun_n56_connectivity.sh — task-connectivity re-extraction at N=56.
#
# WHY A FULL RE-EXTRACTION rather than just adding sub-093. Adding the 56th subject
# shrank the group mask 162004 -> 161984 voxels, so the coverage-limited network masks
# and the AAL90 parcellation were rebuilt against the new mask (one DMN voxel changed).
# Every subject's timeseries is therefore re-extracted through the new definitions, so
# all 218 runs share identical masks. Decided 2026-08-31: exact internal consistency
# preferred over avoiding churn.
#
# Prior outputs archived at connectivity_n55_20260824/ and leida_n55_20260824/.
set -uo pipefail
cd /media/normega/BigStore/Mindlock
export MINDLOCK_ROOT=/media/normega/BigStore/Mindlock
export FSLDIR="$HOME/fsl"; . "$FSLDIR/etc/fslconf/fsl.sh" 2>/dev/null
export PATH="$FSLDIR/share/fsl/bin:$PATH"
echo "##### extract_network_ts.py (task, all subjects, --force)  $(date '+%F %T')"
python3 code/extract_network_ts.py --force --nproc 8 2>&1 || { echo "##### FAILED: extract"; exit 1; }
echo "##### build_connectivity.py  $(date '+%F %T')"
python3 code/build_connectivity.py 2>&1 || { echo "##### FAILED: build_connectivity"; exit 1; }
echo "##### CONNECTIVITY DONE $(date '+%F %T')"
