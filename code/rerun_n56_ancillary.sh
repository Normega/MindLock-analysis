#!/usr/bin/env bash
# rerun_n56_ancillary.sh — regenerate the group tests that group_analysis.sh does NOT drive,
# after sub-093 was re-included (N=56). Written 2026-08-30.
set -uo pipefail
cd /media/normega/BigStore/Mindlock
export MINDLOCK_ROOT=/media/normega/BigStore/Mindlock
for V in A B; do
  for s in E2_group.sh frame_main_effect.sh frame_covariate.sh \
           h1_global_control.sh h1_tissue_nuisance.sh; do
    echo "##### $s $V  $(date '+%F %T')"
    bash "code/$s" "$V" 2>&1 || echo "##### FAILED: $s $V"
  done
done
echo "##### h1_imagery_covariate.sh A B  $(date '+%F %T')"
bash code/h1_imagery_covariate.sh A B 2>&1 || echo "##### FAILED: h1_imagery_covariate.sh"
echo "##### ANCILLARY DONE $(date '+%F %T')"
