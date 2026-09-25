#!/usr/bin/env bash
# rerun_n56_modelbc_full.sh — the REST of the sensitivity-model tests at N=56.
#
# run_model_bc.sh deliberately runs only H1 and H2 ("the question is about H1"). But the
# N=55 archive holds 21 further tests under model B and one under model C, run separately
# with GROUPBASE/RESROOT_BASE overridden. They matter because the supplement's BX
# falsification table quotes all three models side by side (registered 500 vox, model B
# 1250, model C 166), and that table would otherwise mix an N=56 registered row with
# N=55 sensitivity rows.
#
# WHAT THIS ADDS BEYOND THE ARCHIVE: model C previously had only BX_vividness_react_Anal.
# Running the whole BX family under C as well gives the same six tests under every model,
# which is what the multiplicity argument in that table needs. Five model-C BX tests are
# therefore NEW and have no N=55 counterpart — report them as such, not as re-runs.
#
# H1/H2 already exist under both models and will hit the "SKIP (exists)" guard; that is
# intended, they were done by run_model_bc.sh on 2026-09-02.
set -uo pipefail
cd /media/normega/BigStore/Mindlock
export MINDLOCK_ROOT=/media/normega/BigStore/Mindlock
export MINDLOCK_REPO=/media/normega/BigStore/Mindlock/repo
for M in B C; do
  export RESROOT_BASE="$MINDLOCK_ROOT/fsl_results_model$M"
  export GROUPBASE="$MINDLOCK_ROOT/group_model$M"
  echo "##### group_analysis.sh A  (model $M)  $(date '+%F %T')"
  bash code/group_analysis.sh A 5000 2>&1 || echo "##### FAILED: group_analysis model $M"
  echo "##### bx_behav_covariate.sh A  (model $M)  $(date '+%F %T')"
  bash code/bx_behav_covariate.sh A 2>&1 || echo "##### FAILED: bx model $M"
done
echo "##### MODELBC FULL DONE $(date '+%F %T')"
