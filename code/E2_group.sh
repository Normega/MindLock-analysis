#!/usr/bin/env bash
# =============================================================================
# E2_group.sh [A|B] [NPERM] — exploratory hypothesis E2 (OSF xctf6, p. 8)
#
# "The SLN and DMN connectivity scores will be entered separately as covariates
#  of interest into a second-level (group) analysis of the Decentered Reactivity
#  - Analytic Reactivity interaction. A t-test will examine the potential
#  moderating effect of the covariate on whole-brain interaction maps."
#
# So: cope2 (the H2 Dec-Anal interaction), one randomise run per covariate,
# TFCE, two-tailed (design.con carries cov_pos and cov_neg).
#
# This mirrors run_covariate() in group_analysis.sh exactly, except the design
# is built from the E2 covariate CSV rather than scalesWithComposite.csv, and
# the subject list is intersected with those having usable resting-state data.
#
# Prereqs: code/make_rest_confounds.R, code/extract_network_ts.py --task rest,
#          code/E2_rest_covariates.R
#
# Usage:  bash code/E2_group.sh A 5000
# =============================================================================
set -uo pipefail
VARIANT="${1:-A}"
NPERM="${2:-5000}"
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
. "$SCRIPTDIR/config.sh"

FEBASE="$RESROOT_BASE/$VARIANT"
GROUP="$MINDLOCK_ROOT/group/$VARIANT"
BUILD="$SCRIPTDIR/build_group_design.py"
E2CSV="$MINDLOCK_ROOT/group/connectivity/E2_rest_covariates.csv"
GMASK="$GROUP/group_mask.nii.gz"

[ -f "$E2CSV" ] || { echo "missing $E2CSV — run code/E2_rest_covariates.R first" >&2; exit 1; }
[ -f "$GMASK" ] || { echo "missing $GMASK — run code/group_analysis.sh first" >&2; exit 1; }

mapfile -t SUBS < <(for d in "$FEBASE"/sub-*; do s=$(basename "$d"); \
  [ -f "$d/fe/cope2.feat/cope1.nii.gz" ] && echo "$s"; done | sort)
echo "variant $VARIANT: ${#SUBS[@]} subjects with FE cope2"
echo "E2 covariates available for: $(( $(wc -l < "$E2CSV") - 1 )) subjects"

merge_cope() { # <cope_idx> <out4d> <sub...>
  local ci="$1" out="$2"; shift 2
  local files=(); for s in "$@"; do files+=("$FEBASE/$s/fe/cope${ci}.feat/cope1.nii.gz"); done
  fslmerge -t "$out" "${files[@]}"
}

run_e2() { # <test> <covariate>
  local test="$1" cov="$2" d="$GROUP/$1"; mkdir -p "$d"
  if [ -f "$d/${test}_tfce_corrp_tstat2.nii.gz" ]; then echo "[$test] SKIP (exists)"; return; fi
  mapfile -t KEEP < <(python3 "$BUILD" --mode covariate --covariate "$cov" --csv "$E2CSV" \
                        --subjects "${SUBS[@]}" --out "$d/design")
  local kept=(${KEEP[0]})
  echo "[$test] N = ${#kept[@]} (complete-case on resting-state covariate)"
  merge_cope 2 "$d/cope4d.nii.gz" "${kept[@]}"
  echo "[$test] randomise covariate=$cov cope2, $NPERM perms (TFCE, two-tailed)"
  randomise -i "$d/cope4d.nii.gz" -o "$d/$test" -d "$d/design.mat" -t "$d/design.con" \
            -m "$GMASK" -T -n "$NPERM" -x --uncorrp -D
}

run_e2 "E2_sal_interaction" e2_sal
run_e2 "E2_dmn_interaction" e2_dmn

echo
echo "=== E2 results (TFCE pcorr<.05; corrp strictly > 0.95) ==="
THR=$(awk -v n="$NPERM" 'BEGIN{printf "%.6f", 0.95 + 0.5/n}')
for t in E2_sal_interaction E2_dmn_interaction; do
  for tail in 1 2; do
    f="$GROUP/$t/${t}_tfce_corrp_tstat${tail}.nii.gz"
    [ -f "$f" ] || continue
    n=$(fslstats "$f" -l 0.95 -V | awk '{print $1}')
    pk=$(fslstats "$f" -R | awk '{printf "%.4f", $2}')
    printf "  %-22s tail%s (%s): %6s sig vox   peak 1-p = %s\n" \
      "$t" "$tail" "$([ $tail = 1 ] && echo 'cov+' || echo 'cov-')" "$n" "$pk"
  done
done
