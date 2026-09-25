#!/usr/bin/env bash
# rerun_n56_tables.sh — the top-level summary outputs at N=56. None of these are in
# reproduce_R.sh, so none ran during the earlier stage passes.
#
# NOT regenerated here, deliberately:
#   confound_rerun_comparison.txt  historical record of the July 2026 confound re-run,
#                                  documenting a past event. No script produces it.
#   profileScore*.csv              held pending the DepEps winsorisation + composite
#                                  decision; regenerating shifts the risk covariate and
#                                  forces H3_risk_* to re-run.
set -uo pipefail
cd /media/normega/BigStore/Mindlock
export MINDLOCK_ROOT=/media/normega/BigStore/Mindlock
export MINDLOCK_REPO=/media/normega/BigStore/Mindlock/repo
LOGERR=FSL/logs/rerun_n56_tables.err
: > "$LOGERR"
for V in A B; do
  # NOTE: both scripts write their table to STDOUT, not to a file. The committed
  # group/clustertables_<V>.txt and group/roi_covariate_<V>.txt were made by redirecting.
  # Running them without redirection sends the tables to the log and silently leaves the
  # committed files stale — which is exactly what happened on the first pass.
  echo "##### cluster_tables.sh $V  $(date '+%F %T')"
  bash code/cluster_tables.sh "$V" > "group/clustertables_${V}.txt" 2>>"$LOGERR" \
    || echo "##### FAILED: cluster_tables.sh $V"
  echo "##### roi_covariate.sh $V  $(date '+%F %T')"
  bash code/roi_covariate.sh "$V" > "group/roi_covariate_${V}.txt" 2>>"$LOGERR" \
    || echo "##### FAILED: roi_covariate.sh $V"
done
echo "##### frame_reliability.R  $(date '+%F %T')"
Rscript code/frame_reliability.R 2>&1 || echo "##### FAILED: frame_reliability.R"
echo "##### model_compare.sh  $(date '+%F %T')"
bash code/model_compare.sh 2>&1 || echo "##### FAILED: model_compare.sh"
echo "##### variant_compare.sh  $(date '+%F %T')"
bash code/variant_compare.sh 2>&1 || echo "##### FAILED: variant_compare.sh"
echo "##### TABLES DONE $(date '+%F %T')"
