#!/usr/bin/env bash
# rerun_n56_gaps.sh — the two steps missed on the first pass through the N=56 re-run.
#
#  1. beta_series_randomise.sh A — the script beta_series_ratings.R points at was never
#     committed; reconstructed 2026-09-01 and validated byte-identical against the
#     archived N=55 design files.
#  2. x_h4conn_group.sh B — the N=55 archive HAS X_H4conn_on_H2 for variant B (55
#     subjects). Only A was run on the first pass. BX_* and Frame_* really are A-only;
#     this one is not.
set -uo pipefail
cd /media/normega/BigStore/Mindlock
export MINDLOCK_ROOT=/media/normega/BigStore/Mindlock
export MINDLOCK_REPO=/media/normega/BigStore/Mindlock/repo
echo "##### beta_series_randomise.sh A  $(date '+%F %T')"
bash code/beta_series_randomise.sh A 2>&1 || echo "##### FAILED: beta_series_randomise.sh"
echo "##### x_h4conn_group.sh B  $(date '+%F %T')"
bash code/x_h4conn_group.sh B 2>&1 || echo "##### FAILED: x_h4conn_group.sh B"
echo "##### GAPS DONE $(date '+%F %T')"
