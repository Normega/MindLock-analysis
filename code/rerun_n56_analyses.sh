#!/usr/bin/env bash
# rerun_n56_analyses.sh — refit the R analyses on the N=56 connectivity and LEiDA inputs.
# SCALEDATA deliberately unset: keeps profile_score.R skipped so the existing composite is
# used. See rerun_n56_rstages.sh and Outstanding_Information.md Part 7 §6.
set -uo pipefail
cd /media/normega/BigStore/Mindlock
export MINDLOCK_ROOT=/media/normega/BigStore/Mindlock
export MINDLOCK_REPO=/media/normega/BigStore/Mindlock/repo
echo "##### reproduce_R.sh --stage analyses  $(date '+%F %T')"
bash code/reproduce_R.sh --stage analyses 2>&1
echo "##### ANALYSES DONE $(date '+%F %T')"
