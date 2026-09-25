#!/usr/bin/env bash
# rerun_n56_xh4conn.sh — X_H4conn_on_H2 at N=56, then the two scripts that depend on it.
#
# ORDER MATTERS. group/H4conn_covariate.csv must be regenerated from the N=56
# connectivity BEFORE this runs (done 2026-08-31 22:22). coupling_reliability.R and
# selection_bias_check.R both read group/A/X_H4conn_on_H2/{design.keep,design.mat} and
# fail without it — that was the cause of both FAILs in the earlier stage runs.
set -uo pipefail
cd /media/normega/BigStore/Mindlock
export MINDLOCK_ROOT=/media/normega/BigStore/Mindlock
export MINDLOCK_REPO=/media/normega/BigStore/Mindlock/repo
echo "##### x_h4conn_group.sh A  $(date '+%F %T')"
bash code/x_h4conn_group.sh A 2>&1 || { echo "##### FAILED: x_h4conn_group.sh"; exit 1; }
echo "##### coupling_reliability.R  $(date '+%F %T')"
Rscript code/coupling_reliability.R 2>&1 || echo "##### FAILED: coupling_reliability.R"
echo "##### selection_bias_check.R  $(date '+%F %T')"
Rscript code/selection_bias_check.R 2>&1 || echo "##### FAILED: selection_bias_check.R"
echo "##### XH4CONN DONE $(date '+%F %T')"
