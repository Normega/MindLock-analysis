#!/usr/bin/env bash
# =============================================================================
# reproduce_R.sh — end-to-end computational reproduction of the R analyses,
# with the pre-registered composite score (profile_score.R) folded in as a
# computed input rather than an opaque CSV.
#
#   bash code/reproduce_R.sh --check              # preflight only, changes nothing
#   bash code/reproduce_R.sh                      # run everything reproducible here
#   bash code/reproduce_R.sh --stage behavioural  # behavioural | inputs | analyses | figures | all
#   bash code/reproduce_R.sh --no-verify          # skip comparison with committed outputs
#
# STAGE behavioural IS THE PUBLIC PATH. It starts from the date-scrubbed raw E-Prime
# logs in repo/Data/eprime/, rebuilds repo/Data/BehavioralProcessed.csv from them, and
# runs every behavioural analysis on top — no FSL outputs, no controlled-access clinical
# data. It is the whole of what a stranger cloning the public repository can reproduce.
# Everything in the other three stages needs imaging derivatives that are shared on
# request; those stages detect their absence and skip with a message naming what is
# required, rather than failing with a stack trace.
#
# WHY THIS EXISTS. Until now `repo/Data/scalesWithComposite.csv` arrived precomputed
# with no definition in this repository, and several manuscript numbers were traced to
# superseded runs because nothing re-derived them. This driver runs the R layer in
# dependency order and then DIFFS each regenerated output against the committed one,
# so a silent drift shows up as a failed comparison instead of surviving into a draft.
#
# WHAT IT DOES NOT DO. It does not re-run FSL. Everything upstream of the group level —
# FEAT first levels, FLAMEO, randomise, and the python connectivity/LEiDA extraction —
# is assumed present under fsl_results*/ and group/. Those are the long jobs; see
# HANDOFF_Linux.md. This is the R layer only, which is the part that produces the
# numbers quoted in the manuscript.
#
# TIMESTAMPS. Most outputs embed a generation time, so comparisons strip any line
# matching ^Generated before diffing. A difference reported here is a real difference.
# =============================================================================
set -uo pipefail
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
. "$SCRIPTDIR/config.sh"
cd "$MINDLOCK_ROOT"

STAGE="all"; CHECK_ONLY=0; VERIFY=1
while [ $# -gt 0 ]; do
  case "$1" in
    --check)      CHECK_ONLY=1 ;;
    --no-verify)  VERIFY=0 ;;
    --stage)      STAGE="${2:-all}"; shift ;;
    *) echo "unknown argument: $1" >&2; exit 2 ;;
  esac; shift
done

SNAP="${TMPDIR:-/tmp}/reproduce_R_snapshot.$$"
mkdir -p "$SNAP"
trap 'rm -rf "$SNAP"' EXIT
PASS=0; FAIL=0; SKIP=0; DIFFER=0
declare -a NOTES=()

hr(){ printf '%s\n' "------------------------------------------------------------------------"; }

# ---------------------------------------------------------------- preflight --
echo "== PREFLIGHT"
# CORE is needed by every stage; SCALES only by profile_score.R, so a missing psych
# blocks the composite but not the rest of the reproduction.
pkgmiss(){ Rscript -e "cat(paste(setdiff(c($1), rownames(installed.packages())), collapse=' '))" 2>/dev/null; }
aptline(){ for p in $1; do printf 'r-cran-%s ' "$(echo "$p" | tr 'A-Z' 'a-z')"; done; }
MISSING_CORE=$(pkgmiss '"data.table","RNifti","lme4","lmerTest","emmeans","ggplot2","cowplot","ggrepel","ggforce","ggpubr","ggdist","gridExtra","dplyr","tidyr"')
MISSING_SCALES=$(pkgmiss '"psych","readxl"')
MISSING_LOGS=$(pkgmiss '"rprime","tidyverse","wrapr"')
if [ -n "$MISSING_CORE" ]; then
  echo "   R packages MISSING (blocking): $MISSING_CORE"
  echo "     sudo apt install -y $(aptline "$MISSING_CORE")"
else
  echo "   R packages (core): all present"
fi
if [ -n "$MISSING_SCALES" ]; then
  echo "   R packages MISSING (profile_score.R only): $MISSING_SCALES"
  echo "     sudo apt install -y $(aptline "$MISSING_SCALES")"
  echo "     (this project installs R packages as .deb via the r2u repo — see code/setup_R.sh)"
else
  echo "   R packages (composite): all present"
fi
if [ -n "$MISSING_LOGS" ]; then
  echo "   R packages MISSING (raw-log parsing only): $MISSING_LOGS"
  echo "     sudo apt install -y $(aptline "$MISSING_LOGS")"
else
  echo "   R packages (raw logs): all present"
fi

# Data inputs. SCALEDATA holds the two item-level workbooks that define profileScore;
# they are controlled-access and deliberately outside this repository.
SCALEDATA="${SCALEDATA:-}"
HAVE_SCALES=0
if [ -n "$SCALEDATA" ] && [ -f "$SCALEDATA/baseline_combined.xlsx" ] && [ -f "$SCALEDATA/24hour.xlsx" ]; then
  HAVE_SCALES=1; echo "   SCALEDATA: $SCALEDATA (both workbooks present)"
else
  echo "   SCALEDATA: NOT SET or incomplete — profile_score.R will be skipped"
  echo "     needs baseline_combined.xlsx and 24hour.xlsx"
  echo "     (shared drive: I:/Shared drives/MindLock/Data/ScaleData/)"
fi

# The public core: everything --stage behavioural needs. Missing either is fatal.
HAVE_BEHAV=1
for f in repo/Data/BehavioralProcessed.csv repo/Data/motionQC.csv; do
  [ -e "$f" ] && echo "   ok   $f" || { echo "   MISS $f  (blocking)"; HAVE_BEHAV=0; NOTES+=("missing input: $f"); }
done
# The raw logs C1 rebuilds BehavioralProcessed.csv from (code/scrub_eprime_logs.R).
# Without them, or without rprime, stage 0 starts from the committed CSV instead.
HAVE_LOGS=0
if [ -d repo/Data/eprime ]; then
  HAVE_LOGS=1; echo "   ok   repo/Data/eprime/ ($(find repo/Data/eprime -name '*.txt' | wc -l) E-Prime logs)"
else
  echo "   --   repo/Data/eprime/ absent: BehavioralProcessed.csv will not be rebuilt from raw logs"
fi

# Imaging derivatives and controlled-access clinical data. Absent in the public
# repository by design, so report their absence as a state, not as an error.
HAVE_IMAGING=1
for f in group/connectivity/connectivity_long.csv group/connectivity/connectivity_per_run.csv \
         group/leida/task_occupancy.csv group/A/H2_DecVsAnal/cope4d.nii.gz; do
  [ -e "$f" ] || HAVE_IMAGING=0
done
[ -d fsl_results/A ] || HAVE_IMAGING=0
if [ "$HAVE_IMAGING" = 1 ]; then
  echo "   ok   imaging derivatives (fsl_results/, group/)"
else
  echo "   --   imaging derivatives ABSENT: stages inputs/analyses/figures will be skipped"
  echo "        These are controlled-access. See the README section 'Requesting the"
  echo "        controlled data'. Only --stage behavioural runs without them."
fi
[ -e repo/Data/scalesWithComposite.csv ] && echo "   ok   repo/Data/scalesWithComposite.csv" \
  || echo "   --   repo/Data/scalesWithComposite.csv absent (controlled-access)"

if [ "$CHECK_ONLY" = 1 ]; then
  hr; echo "preflight only; nothing was run."
  [ -n "$MISSING_CORE" ] && exit 1 || exit 0
fi
[ -n "$MISSING_CORE" ] && { echo; echo "ABORT: install the core packages first."; exit 1; }
[ "$HAVE_BEHAV" = 0 ] && { echo; echo "ABORT: the behavioural inputs above are required by every stage."; exit 1; }
# psych missing only disables the composite stage, so downgrade SCALEDATA rather than abort.
if [ -n "$MISSING_SCALES" ] && [ "$HAVE_SCALES" = 1 ]; then
  echo "   -> profile_score.R disabled: $MISSING_SCALES not installed"
  HAVE_SCALES=0
fi
if [ -n "$MISSING_LOGS" ] && [ "$HAVE_LOGS" = 1 ]; then
  echo "   -> C1 (raw logs) disabled: $MISSING_LOGS not installed"
  HAVE_LOGS=0
fi

# ------------------------------------------------------------------ runners --
# run <label> <output-to-verify|-> <command...>
# Several outputs may be verified at once: separate them with spaces in one argument.
run(){
  local label="$1" outs="$2"; shift 2
  printf "   %-44s " "$label"
  local -a pairs=()
  local out snap
  if [ "$VERIFY" = 1 ] && [ "$outs" != "-" ]; then
    for out in $outs; do
      [ -f "$out" ] || continue
      snap="$SNAP/$(echo "$out" | tr '/' '_')"; cp "$out" "$snap"; pairs+=("$snap|$out")
    done
  fi
  local log="$SNAP/$(echo "$label" | tr ' /' '__').log"
  if ! "$@" >"$log" 2>&1; then
    echo "FAIL"; FAIL=$((FAIL+1))
    NOTES+=("FAILED: $label — see $log"); sed -n '$p' "$log" | sed 's/^/        /'
    return
  fi
  if [ ${#pairs[@]} -gt 0 ]; then
    # Strip anything that legitimately changes between identical runs before comparing:
    # generation timestamps (not always at line start — leida_* prefixes them) and
    # elapsed-time reports like "(4.4 s)". Everything else is a real difference.
    local strip='Generated|\([0-9.]+ s\)|^R:? +version|elapsed' p bad=0
    for p in "${pairs[@]}"; do
      snap="${p%%|*}"; out="${p#*|}"
      if ! diff -q <(grep -avE "$strip" "$snap") <(grep -avE "$strip" "$out") >/dev/null 2>&1; then
        bad=1; NOTES+=("DIFFERS from committed: $out")
      fi
    done
    if [ "$bad" = 0 ]; then
      echo "ok (reproduces)"; PASS=$((PASS+1))
    else
      echo "DIFFERS"; DIFFER=$((DIFFER+1))
    fi
  else
    echo "ok"; PASS=$((PASS+1))
  fi
}
skip(){ printf "   %-44s %s\n" "$1" "skipped — $2"; SKIP=$((SKIP+1)); NOTES+=("skipped: $1 ($2)"); }

R(){ MINDLOCK_ROOT="$MINDLOCK_ROOT" Rscript "$@"; }

# --------------------------------------------------------- stage: behavioural --
# Runs from repo/Data/ alone. This is the public repository's headline claim, so it
# must never acquire a dependency on fsl_results/ or on controlled-access clinical
# data. The analysis sample comes from code/analysis_sample.R, which prefers
# group/A/H1_SuiVsNeu/design.keep when present and otherwise derives the identical
# 56 IDs from repo/Data/motionQC.csv.
if [ "$STAGE" = "all" ] || [ "$STAGE" = "behavioural" ]; then
  hr; echo "== STAGE 0  behavioural (no imaging, no clinical data)"
  # C1 first: everything below reads the CSV it writes. Comparing that CSV with the
  # committed one is the check that the published raw logs are the analysed ones.
  if [ "$HAVE_LOGS" = 1 ]; then
    run "C1_Read_eprime_data.R (raw logs)" repo/Data/BehavioralProcessed.csv \
        env MINDLOCK_ROOT="$MINDLOCK_ROOT" MINDLOCK_EPRIME="$MINDLOCK_ROOT/repo/Data/eprime" Rscript repo/Rcode/C1_Read_eprime_data.R
  else
    skip "C1_Read_eprime_data.R" "repo/Data/eprime/ or rprime absent; starting from the committed CSV"
  fi
  # C2's figures are PDFs (compared by existence only, like the figures stage); its
  # four HTML tables are compared byte for byte.
  run "C2_Process_and_plot_behavioral_data.R" \
      "repo/Tables/Table1_Imagery_Ratings.html repo/Tables/Table2_Flanker_RT.html repo/Tables/Table3_Flanker_ACC.html repo/Tables/Table4_Ratings_Relationship.html" \
      R repo/Rcode/C2_Process_and_plot_behavioral_data.R
  run "make_behav_covariates.R"    group/behav_covariates.csv         R code/make_behav_covariates.R
  run "behavioural_ratings.R"      group/behavioural_ratings.txt      R code/behavioural_ratings.R
  run "behavioural_multilevel.R"   group/behavioural_multilevel.txt   R code/behavioural_multilevel.R
  # Figure 1 lives here, not in the figures stage, because it is the one figure that
  # regenerates from the public data alone.
  if [ -f code/make_fig1_behavioural.R ]; then
    run "make_fig1_behavioural.R"  -                                  R code/make_fig1_behavioural.R
    [ -f figures/Figure1_behavioural.png ] || NOTES+=("figure not produced: figures/Figure1_behavioural.png")
  else
    skip "make_fig1_behavioural.R" "script absent"
  fi
fi

# -------------------------------------------------------------- stage: inputs --
if { [ "$STAGE" = "all" ] || [ "$STAGE" = "inputs" ]; } && [ "$HAVE_IMAGING" = 0 ]; then
  hr; echo "== STAGE 1  derived inputs — SKIPPED, imaging derivatives absent"
  skip "stage inputs" "needs group/connectivity/ and fsl_results/A (controlled access)"
elif [ "$STAGE" = "all" ] || [ "$STAGE" = "inputs" ]; then
  hr; echo "== STAGE 1  derived inputs"
  if [ "$HAVE_SCALES" = 1 ]; then
    # profileScore is PC1 of ten variables, three of which are this study's own
    # outcomes. Regenerating it here is what makes the composite auditable; see the
    # header of profile_score.R before using it as a predictor of those outcomes.
    run "profile_score.R (full composite)"   -  env SCALEDATA="$SCALEDATA" Rscript code/profile_score.R
    run "profile_score.R (trait-only)"       -  env SCALEDATA="$SCALEDATA" TRAIT_ONLY=1 Rscript code/profile_score.R
    # The only real test of the port: does it reproduce the distributed composite?
    printf "   %-44s " "verify profileScore vs committed CSV"
    R -e '
      suppressPackageStartupMessages(library(data.table))
      a <- fread("group/profileScore.csv")
      b <- fread("repo/Data/scalesWithComposite.csv")
      key <- function(x) sprintf("sub-%03d", as.integer(gsub("\\D","",as.character(x))))
      a[, sid := key(subid)]; b[, sid := key(subid)]
      m <- merge(a[, .(sid, new = profileScore)], b[, .(sid, old = profileScore)], by = "sid")
      m <- m[!is.na(new) & !is.na(old)]
      r <- cor(m$new, m$old)
      # PC1 sign is arbitrary, so |r| is the criterion, not equality.
      #
      # THRESHOLD. 0.999, not 0.9999. psych::pca(missing = TRUE) IMPUTES missing
      # inputs, and the imputation is version-sensitive, so participants missing
      # several of the ten inputs will not match to machine precision across psych
      # versions. Measured 2026-08-16 against psych 2.6.5: |r| = 0.999989 among the
      # 40 participants with complete data, 0.999778 overall. The entire shortfall
      # was one participant (sub-014) missing 4 of 10 inputs. A drop below 0.999
      # would be too large to explain that way and should be treated as a real
      # divergence in the port.
      cat(sprintf("n = %d, |r| = %.6f %s\n", nrow(m), abs(r),
                  if (abs(r) > 0.999) "REPRODUCED" else "*** DOES NOT REPRODUCE ***"))' \
      2>&1 | tail -1 | sed 's/^/ /'
  else
    skip "profile_score.R" "SCALEDATA not set"
  fi
  run "make_behav_covariates.R" group/behav_covariates.csv          R code/make_behav_covariates.R
  run "E2_rest_covariates.R"    group/connectivity/E2_rest_covariates.txt R code/E2_rest_covariates.R
  run "make_h4conn_covariate.R" group/H4conn_covariate.csv          R code/make_h4conn_covariate.R
fi

# ------------------------------------------------------------ stage: analyses --
if { [ "$STAGE" = "all" ] || [ "$STAGE" = "analyses" ]; } && [ "$HAVE_IMAGING" = 0 ]; then
  hr; echo "== STAGE 2  analyses — SKIPPED, imaging derivatives absent"
  skip "stage analyses" "needs fsl_results/, group/connectivity/, group/leida/ (controlled access)"
elif [ "$STAGE" = "all" ] || [ "$STAGE" = "analyses" ]; then
  hr; echo "== STAGE 2  analyses"
  # behavioural_ratings.R and behavioural_multilevel.R moved to STAGE 0; they run
  # there under --stage all, and are not repeated here.
  run "reliability_icc.R (registered)" group/reliability_icc.txt      R code/reliability_icc.R
  run "reliability_icc.R (model B)"    group/reliability_icc_modelB.txt R code/reliability_icc.R B
  run "reliability_icc.R (model C)"    group/reliability_icc_modelC.txt R code/reliability_icc.R C
  run "coupling_reliability.R"     group/coupling_reliability.txt     R code/coupling_reliability.R
  run "e2_reliability.R"           group/e2_reliability.txt           R code/e2_reliability.R
  run "H4H5_models.R"              group/connectivity/H4H5_results.txt R code/H4H5_models.R
  run "E1_differentiation.R"       group/E1_differentiation.txt       R code/E1_differentiation.R
  run "leida_task_analysis.R"      group/leida/task_results.txt       R code/leida_task_analysis.R
  run "leida_family_occupancy.R"   group/leida/family_occupancy.txt   R code/leida_family_occupancy.R
  run "vis_coupling_leida_band.R"  group/leida/vis_coupling_leida_band.txt R code/vis_coupling_leida_band.R
  run "rating_covariate_matrix.R"  group/rating_covariate_matrix.txt  R code/rating_covariate_matrix.R
  run "composite_risk_stress_test.R" group/composite_risk_stress_test.txt R code/composite_risk_stress_test.R
  run "selection_bias_check.R"     group/selection_bias_check.txt     R code/selection_bias_check.R
  run "covariate_pattern_reproducibility.R" group/covariate_pattern_reproducibility.txt R code/covariate_pattern_reproducibility.R
  run "roi_covariate_modelB.R"     group/roi_covariate_modelB.txt     R code/roi_covariate_modelB.R
  run "H4xH2_coupling_differentiation.R" group/H4xH2_coupling_differentiation.txt R code/H4xH2_coupling_differentiation.R
  run "beta_series_roi.R"          group/beta_series_roi.txt          R code/beta_series_roi.R
fi

# ------------------------------------------------------------- stage: figures --
if { [ "$STAGE" = "all" ] || [ "$STAGE" = "figures" ]; } && [ "$HAVE_IMAGING" = 0 ]; then
  hr; echo "== STAGE 3  figures — SKIPPED, imaging derivatives absent"
  skip "stage figures" "all but Figure 1 render from imaging maps (controlled access)"
elif [ "$STAGE" = "all" ] || [ "$STAGE" = "figures" ]; then
  hr; echo "== STAGE 3  figures"
  # Figures are compared by existence and mtime only: PNG bytes differ run to run
  # (font hinting, compression), so a byte diff would report noise as drift.
  # make_fig1_behavioural.R is NOT here — it belongs to STAGE 0, being the only
  # figure that regenerates without imaging data.
  for spec in "make_fig2_h1.R:Figure2_H1.png" \
              "make_fig_frame.R:Figure_frame.png" \
              "make_fig_network.R:Figure6_network.png" \
              "make_fig_reliability.R:Figure5_reliability.png" \
              "make_H4_figure.R:H4_reversal.png"; do
    s="${spec%%:*}"; png="figures/${spec##*:}"
    [ -f "code/$s" ] || { skip "$s" "script absent"; continue; }
    run "$s" - R "code/$s"
    [ -f "$png" ] || NOTES+=("figure not produced: $png")
  done
fi

# ------------------------------------------------------------------- summary --
hr
echo "== SUMMARY   ok:$PASS  differs:$DIFFER  failed:$FAIL  skipped:$SKIP"
if [ ${#NOTES[@]} -gt 0 ]; then
  echo
  printf '%s\n' "${NOTES[@]}" | sed 's/^/   /'
fi
[ "$DIFFER" -gt 0 ] && echo && echo "   NOTE: 'DIFFERS' means a regenerated output no longer matches the committed"
[ "$DIFFER" -gt 0 ] && echo "   one. That is the signal this driver exists to produce — investigate before"
[ "$DIFFER" -gt 0 ] && echo "   quoting either version."
[ "$FAIL" -gt 0 ] && exit 1
exit 0
