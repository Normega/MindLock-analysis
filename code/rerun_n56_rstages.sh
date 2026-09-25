#!/usr/bin/env bash
# rerun_n56_rstages.sh — waits for the frame chain, then runs the R pipeline at N=56.
# SCALEDATA is deliberately NOT exported: that keeps profile_score.R skipped so the existing
# scalesWithComposite.csv is used unchanged. Regenerating the composite would shift the `risk`
# covariate and force H3_risk_* to re-run, and the question of whether the composite should
# retain state reactivity (F2) is still open. Do not set SCALEDATA here without deciding that.
set -uo pipefail
cd /media/normega/BigStore/Mindlock
export MINDLOCK_ROOT=/media/normega/BigStore/Mindlock
export MINDLOCK_REPO=/media/normega/BigStore/Mindlock/repo
while ! grep -q 'FRAME CHAIN DONE\|FAILED' FSL/logs/rerun_n56_frame.log 2>/dev/null; do sleep 60; done
echo "##### frame chain settled, starting R stages $(date '+%F %T')"
bash code/reproduce_R.sh --stage all 2>&1
echo "##### R STAGES DONE $(date '+%F %T')"
