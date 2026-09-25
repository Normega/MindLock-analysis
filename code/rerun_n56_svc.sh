#!/usr/bin/env bash
# rerun_n56_svc.sh — small-volume correction for the H3 covariate x condition matrix,
# at N=56. Variant A only: the N=55 archive has SVC_* maps under A alone.
# Writes group/A/H3_<cov>_simple_<cond>/SVC_<cov>_* and group/svc_matrix_A.txt.
set -uo pipefail
cd /media/normega/BigStore/Mindlock
export MINDLOCK_ROOT=/media/normega/BigStore/Mindlock
echo "##### svc_covariates.sh A  $(date '+%F %T')"
bash code/svc_covariates.sh A 2>&1 || echo "##### FAILED: svc_covariates.sh A"
echo "##### SVC DONE $(date '+%F %T')"
