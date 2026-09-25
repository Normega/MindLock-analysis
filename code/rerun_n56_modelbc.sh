#!/usr/bin/env bash
# rerun_n56_modelbc.sh — the two pre-declared sensitivity models at N=56.
#
# Model B (+temporal derivatives) and Model C (+white-matter regressor) were last run in
# early August at N=55 and were missed on the first pass through the N=56 re-run. The
# manuscript reports both in Supplement S2, and Model C carries the Discussion's "44% loss
# of extent" concession, so they cannot stay at 55 while the registered model is at 56.
#
# Prior outputs archived at group_model{B,C}_n55_20260824/; group_model{B,C}/A cleared so
# the group stage re-runs rather than hitting its "SKIP (exists)" guard.
#
# NPROC=10 per the RAM ceiling on this box. First level is idempotent, so only sub-093's
# four runs are newly fitted per model; FE and group re-run in full.
set -uo pipefail
cd /media/normega/BigStore/Mindlock
export MINDLOCK_ROOT=/media/normega/BigStore/Mindlock
export MINDLOCK_REPO=/media/normega/BigStore/Mindlock/repo
for M in B C; do
  echo "##### run_model_bc.sh $M  $(date '+%F %T')"
  bash code/run_model_bc.sh "$M" 10 2>&1 || { echo "##### FAILED: run_model_bc.sh $M"; continue; }
done
echo "##### MODELBC DONE $(date '+%F %T')"
