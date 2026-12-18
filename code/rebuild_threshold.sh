#!/usr/bin/env bash
# rebuild_threshold.sh — rebuild everything downstream of the whole-brain threshold.
#
#   bash code/rebuild_threshold.sh            # all steps
#   bash code/rebuild_threshold.sh --no-figures
#
# Run after changing PFWE_TAIL in code/config.sh. No registered randomise map is re-run:
# thresholding happens after inference, so only masks, ROIs, tables, R analyses that
# read thresholded maps, and figures change. The one exception is the small-volume
# correction (svc_covariates.sh), whose search volumes are thresholded maps, so its
# randomise runs are repeated inside the new volumes.
#
# Order matters: ROIs and figure data first, because the R analyses and figures read them.
set -uo pipefail
FIGS=1; [ "${1:-}" = "--no-figures" ] && FIGS=0
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
. "$SCRIPTDIR/config.sh"
cd "$MINDLOCK_ROOT"
export MINDLOCK_ROOT MINDLOCK_REPO="$MINDLOCK_ROOT/repo"
echo "##### threshold rebuild: pFWE < $PFWE_TAIL per tail, corrp > $(corrp_thr)  $(date '+%F %T')"
step(){ echo; echo "##### $1  $(date '+%F %T')"; shift; "$@" || echo "##### FAILED: $*"; }

# 1. ROIs and figure data
step "make_result_rois A"      bash code/make_result_rois.sh A
step "prep_figdata A"          bash code/prep_figdata.sh A
step "prep_figdata B"          bash code/prep_figdata.sh B
step "prep_figdata modelB A"   env MODEL=B bash code/prep_figdata.sh A

# 2. map-level tables
for V in A B; do
  step "cluster_tables $V" sh -c "bash code/cluster_tables.sh $V > group/clustertables_$V.txt"
  step "roi_covariate $V"  sh -c "bash code/roi_covariate.sh $V > group/roi_covariate_$V.txt"
done
step "cluster_tables frame A" sh -c 'CONTRASTS_OVERRIDE="Frame_DecVsAnal:2:Frame  Analytic > Decentered;Frame_DecVsAnal:1:Frame  Decentered > Analytic" bash code/cluster_tables.sh A > group/clustertables_frame_A.txt'
step "cluster_tables modelB A" sh -c 'GROUPBASE=$MINDLOCK_ROOT/group_modelB bash code/cluster_tables.sh A > group/clustertables_modelB_A.txt'
step "map_summary A"           bash code/map_summary.sh A
step "map_summary modelB A"    env GROUPBASE="$MINDLOCK_ROOT/group_modelB" bash code/map_summary.sh A
step "map_summary modelC A"    env GROUPBASE="$MINDLOCK_ROOT/group_modelC" bash code/map_summary.sh A
step "model_compare"           bash code/model_compare.sh B C
step "variant_compare"         bash code/variant_compare.sh
step "score_registered_regions" bash code/score_registered_regions.sh
step "threshold_sensitivity A" bash code/threshold_sensitivity.sh A
step "h2_order_covariate"      env SKIP_RANDOMISE=1 bash code/h2_order_covariate.sh
for V in A B; do
  step "h1_global_control $V"  env SKIP_RANDOMISE=1 bash code/h1_global_control.sh $V
  step "h1_tissue_nuisance $V" env SKIP_RANDOMISE=1 bash code/h1_tissue_nuisance.sh $V
done
step "svc_covariates A"        bash code/svc_covariates.sh A

# 3. R analyses that read thresholded maps or the ROIs above (outside reproduce_R.sh)
for s in frame_reliability crossover_crossvalidated order_carryover_imaging; do
  step "$s.R" Rscript code/$s.R
done
step "reproduce_R.sh analyses" bash code/reproduce_R.sh --stage analyses

# 4. figures that draw thresholded maps (Figure 1 and the coupling figure do not)
if [ "$FIGS" = 1 ]; then
  for s in make_fig2_maineffects make_fig3 make_fig_cells make_fig_frame make_fig2_h1 make_fig_reliability make_H4_figure; do
    [ -f "code/$s.R" ] && step "$s.R" Rscript "code/$s.R"
  done
  step "make_fig3.R B" Rscript code/make_fig3.R B
  # supplementary figures
  step "make_fig2_h1.R B"    Rscript code/make_fig2_h1.R B
  step "make_fig4.R A"       Rscript code/make_fig4.R A
  step "make_h1_slices.R A"  Rscript code/make_h1_slices.R A
fi
echo; echo "##### threshold rebuild DONE $(date '+%F %T')"
