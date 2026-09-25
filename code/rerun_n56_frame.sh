#!/usr/bin/env bash
# rerun_n56_frame.sh — the frame chain at N=56. Variant A only: the N=55 archive has no
# Frame_* under variant B, so B was never in scope. Order matters — frame_covariate.sh
# reads the cope4d that frame_main_effect_fe.sh produces.
set -uo pipefail
cd /media/normega/BigStore/Mindlock
export MINDLOCK_ROOT=/media/normega/BigStore/Mindlock
echo "##### frame_main_effect_fe.sh A  $(date '+%F %T')"
bash code/frame_main_effect_fe.sh A 2>&1 || { echo "##### FAILED: frame_main_effect_fe.sh A"; exit 1; }
echo "##### frame_covariate.sh A  $(date '+%F %T')"
bash code/frame_covariate.sh A 2>&1 || echo "##### FAILED: frame_covariate.sh A"
echo "##### FRAME CHAIN DONE $(date '+%F %T')"
