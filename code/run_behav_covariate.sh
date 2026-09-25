#!/usr/bin/env bash
# one matched behavioural-covariate test; $BASE selects registered vs model B
set -uo pipefail
TEST=$1; CI=$2; COV=$3
R=/media/normega/BigStore/Mindlock
FEBASE=$RESROOT_BASE/A; GROUP=$GROUPBASE/A; d=$GROUP/$TEST
[ -f "$d/${TEST}_tfce_corrp_tstat2.nii.gz" ] && { echo "[$TEST] SKIP"; exit 0; }
mkdir -p "$d"
mapfile -t SUBS < <(for x in "$FEBASE"/sub-*; do s=$(basename "$x"); \
  [ -f "$x/fe/cope1.feat/cope1.nii.gz" ] && echo "$s"; done | sort)
mapfile -t KEEP < <(python3 $R/code/build_group_design.py --mode covariate --covariate "$COV" \
  --csv $R/group/behav_covariates.csv --subjects "${SUBS[@]}" --out "$d/design")
kept=(${KEEP[0]}); files=()
for s in "${kept[@]}"; do files+=("$FEBASE/$s/fe/cope${CI}.feat/cope1.nii.gz"); done
fslmerge -t "$d/cope4d.nii.gz" "${files[@]}"
echo "[$TEST] $(date +%H:%M:%S) start cope$CI cov=$COV N=${#kept[@]}"
randomise -i "$d/cope4d.nii.gz" -o "$d/$TEST" -d "$d/design.mat" -t "$d/design.con" \
          -m "$GROUP/group_mask.nii.gz" -T -n 5000 -x --uncorrp -D > "$d/randomise.log" 2>&1
echo "[$TEST] $(date +%H:%M:%S) DONE"
