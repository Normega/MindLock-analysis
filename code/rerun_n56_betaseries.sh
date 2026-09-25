#!/usr/bin/env bash
# rerun_n56_betaseries.sh — BetaSeries_{distress,vividness} at N=56, variant A only
# (the N=55 archive has no BetaSeries_* under B, so B was never in scope).
#
# Waits for the X_H4conn randomise to clear rather than contending for CPU.
# Independent of that step otherwise: it reads first-level copes 5-8, already at N=56.
# Expect fewer than 56 retained — the archived design kept 52, dropping participants
# without complete ratings across all 16 blocks.
set -uo pipefail
cd /media/normega/BigStore/Mindlock
export MINDLOCK_ROOT=/media/normega/BigStore/Mindlock
export MINDLOCK_REPO=/media/normega/BigStore/Mindlock/repo
while ! grep -q 'XH4CONN DONE\|FAILED: x_h4conn' FSL/logs/rerun_n56_xh4conn.log 2>/dev/null; do sleep 60; done
echo "##### beta_series_ratings.R A  $(date '+%F %T')"
Rscript code/beta_series_ratings.R A 2>&1 || echo "##### FAILED: beta_series_ratings.R"
echo "##### beta_series_roi.R  $(date '+%F %T')"
Rscript code/beta_series_roi.R 2>&1 || echo "##### FAILED: beta_series_roi.R"
echo "##### BETASERIES DONE $(date '+%F %T')"
