#!/usr/bin/env bash
# bx_behav_covariate.sh [A|B]        (NPERM=5000 via env)
#
# RECONSTRUCTED 2026-08-31. The original driver for the "BX" matched behavioural-covariate
# family was never committed — commit c8aa2de (2026-08-04) added the design matrices and
# randomise logs but no script. This file reproduces it from those archived artefacts.
#
# HOW IT WAS RECONSTRUCTED, and how you can check the reconstruction:
#   * The archived design.mat second column matches z(v_react_ana) over the 55 retained
#     subjects to 5e-7 using POPULATION SD (ddof=0) — the same standardisation
#     build_group_design.py applies. Sample SD (ddof=1) does not fit (max diff 0.037).
#   * The archived cope4d.nii.gz is BYTE-IDENTICAL (md5 c2d5c4031568...) to
#     SE_reactivity_Anal/cope4d.nii.gz, which group_analysis.sh builds from cope4.
#   * design.con is the standard two-tailed covariate pair (cov_pos [0 1], cov_neg [0 -1]).
#   * randomise flags are taken verbatim from the archived randomise.log:
#       -T -n 5000 -x --uncorrp -D
#
# WHAT IT TESTS. Six matched tests, each pairing a brain contrast with the behavioural
# quantity that contrast should reflect if the manipulation works as described:
#
#     brain contrast              cope   behavioural covariate
#     interaction (Dec-Anal)        2    {v,d}_inter
#     simple effect, Decentered     3    {v,d}_react_dec
#     simple effect, Analytic       4    {v,d}_react_ana
#
# At N=55 five were null and one survived: greater behavioural VIVIDNESS reactivity predicted
# greater brain reactivity in the ANALYTIC mode, p_corr = .009 — which does NOT survive
# correction across the six tests. Run all six; the family size is the point.
#
# Unregistered and exploratory. Reads fsl_results/<V>/, group/behav_covariates.csv;
# writes group/<V>/BX_*/.
set -uo pipefail
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
. "$SCRIPTDIR/config.sh"

VARIANT="${1:?usage: bx_behav_covariate.sh <A|B>}"
NPERM="${NPERM:-5000}"
FEBASE="$RESROOT_BASE/$VARIANT"
GROUP="${GROUPBASE:-$MINDLOCK_ROOT/group}/$VARIANT"
BUILD="$SCRIPTDIR/build_group_design.py"
CSV="$MINDLOCK_ROOT/group/behav_covariates.csv"
GMASK="$GROUP/group_mask.nii.gz"

[ -f "$CSV" ]   || { echo "no behav_covariates.csv — run make_behav_covariates.R first" >&2; exit 1; }
[ -f "$GMASK" ] || { echo "no group mask — run group_analysis.sh $VARIANT first" >&2; exit 1; }

mapfile -t SUBS < <(for d in "$FEBASE"/sub-*; do s=$(basename "$d"); \
  [ -f "$d/fe/cope1.feat/cope1.nii.gz" ] && echo "$s"; done | sort)
echo "variant $VARIANT: ${#SUBS[@]} subjects with FE copes"

run_bx() { # <test> <cope_idx> <cov>
  local test="$1" ci="$2" cov="$3" d="$GROUP/$1"; mkdir -p "$d"
  if [ -f "$d/${test}_tfce_corrp_tstat2.nii.gz" ]; then
    echo "[$test] SKIP (already two-tailed) — move $d aside to re-run"; return
  fi
  mapfile -t KEEP < <(python3 "$BUILD" --mode covariate --covariate "$cov" \
                        --csv "$CSV" --subjects "${SUBS[@]}" --out "$d/design")
  local kept=(${KEEP[0]})
  local files=(); for s in "${kept[@]}"; do files+=("$FEBASE/$s/fe/cope${ci}.feat/cope1.nii.gz"); done
  fslmerge -t "$d/cope4d.nii.gz" "${files[@]}"
  echo "[$test] randomise covariate=$cov cope$ci, N=${#kept[@]}, $NPERM perms (TFCE, two-tailed)"
  randomise -i "$d/cope4d.nii.gz" -o "$d/$test" -d "$d/design.mat" -t "$d/design.con" \
            -m "$GMASK" -T -n "$NPERM" -x --uncorrp -D 2>&1 | tee "$d/randomise.log"
  for tail in 1 2; do
    local f="$d/${test}_tfce_corrp_tstat${tail}.nii.gz"
    [ -f "$f" ] && echo "   tstat$tail  $(fslstats "$f" -l "$(corrp_thr "$NPERM")" -V | awk '{print $1}') voxels (corrp > $(corrp_thr "$NPERM"))"
  done
}

run_bx BX_vividness_interaction 2 v_inter
run_bx BX_distress_interaction  2 d_inter
run_bx BX_vividness_react_Dec   3 v_react_dec
run_bx BX_distress_react_Dec    3 d_react_dec
run_bx BX_vividness_react_Anal  4 v_react_ana
run_bx BX_distress_react_Anal   4 d_react_ana

echo "BX FAMILY DONE variant $VARIANT $(date '+%F %T')"
