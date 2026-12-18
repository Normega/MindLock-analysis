#!/usr/bin/env bash
# rerun_h3risk_winsorised.sh — re-run the three H3 risk-moderation tests in every tree
# against the CORRECTED composite risk score.
#
# WHY. profileScore's DepEps input previously discarded the ten "too many to individuate"
# depressive-episode answers (coded 40 or 99) as missing. Those codes are high values, not
# missing values; code/profile_score.R now winsorises them to the highest countable answer
# in the sample (12). The corrected composite correlates r = +0.993 with the old one, so
# this is expected to CONFIRM rather than change the H3 risk results — but the reported
# maps have to be the ones the documented covariate definition actually produces.
#
# Only H3_risk_* is affected. H3_ffmq_* and H3_rrs_* use questionnaire totals that this
# change does not touch, and every one-sample test is covariate-free. group_analysis.sh's
# "SKIP (already two-tailed)" guard leaves all of those alone, which is why this script
# clears ONLY the H3_risk_* directories.
#
# Trees: registered A and B, plus model B and model C (variant A only, as those trees run).
set -uo pipefail
ROOT="${MINDLOCK_ROOT:-/media/normega/BigStore/Mindlock}"
CODE="$ROOT/code"
NPERM="${NPERM:-5000}"
. "$CODE/config.sh"
THR=$(corrp_thr "$NPERM")
STAMP="$(date +%Y%m%d)"
ARCH="$ROOT/group/h3risk_precomposite_$STAMP"
LOG="$ROOT/group/rerun_h3risk_$STAMP.log"

# tree spec: <label>|<GROUPBASE>|<RESROOT_BASE>|<variant>
TREES=(
  "registered_A|$ROOT/group|$ROOT/fsl_results|A"
  "registered_B|$ROOT/group|$ROOT/fsl_results|B"
  "modelB_A|$ROOT/group_modelB|$ROOT/fsl_results_modelB|A"
  "modelC_A|$ROOT/group_modelC|$ROOT/fsl_results_modelC|A"
)
TESTS=(H3_risk_interaction H3_risk_simple_Dec H3_risk_simple_Anal)

exec > >(tee -a "$LOG") 2>&1
echo "=== H3 risk re-run against winsorised composite — $(date) ==="
echo "composite: $ROOT/group/profileScore.csv"
md5sum "$ROOT/group/profileScore.csv"

mkdir -p "$ARCH"
for spec in "${TREES[@]}"; do
  IFS='|' read -r label gb rb var <<< "$spec"
  for t in "${TESTS[@]}"; do
    d="$gb/$var/$t"
    [ -d "$d" ] || { echo "!! $label/$t absent, nothing to archive"; continue; }
    mkdir -p "$ARCH/$label"
    cp -a "$d" "$ARCH/$label/$t"
    rm -rf "$d"
  done
done
echo "archived pre-correction maps to $ARCH"

for spec in "${TREES[@]}"; do
  IFS='|' read -r label gb rb var <<< "$spec"
  echo "--- $label ($(date +%H:%M:%S)) ---"
  GROUPBASE="$gb" RESROOT_BASE="$rb" SKIP_EXPLORATORY=1 \
    bash "$CODE/group_analysis.sh" "$var" "$NPERM"
done

echo "=== verification ==="
for spec in "${TREES[@]}"; do
  IFS='|' read -r label gb rb var <<< "$spec"
  for t in "${TESTS[@]}"; do
    d="$gb/$var/$t"
    n=$(wc -l < "$d/design.keep" 2>/dev/null || echo 0)
    for s in 1 2; do
      f="$d/${t}_tfce_corrp_tstat${s}.nii.gz"
      if [ -f "$f" ]; then
        printf "%-14s %-22s N=%-3s tstat%s sig=%s maxcorrp=%s\n" "$label" "$t" "$n" "$s" \
          "$(fslstats "$f" -l "$THR" -V | awk '{print $1}')" "$(fslstats "$f" -R | awk '{print $2}')"
      else
        printf "%-14s %-22s N=%-3s tstat%s *** MISSING ***\n" "$label" "$t" "$n" "$s"
      fi
    done
  done
done
echo "H3RISK RERUN DONE $(date '+%Y-%m-%d %H:%M:%S')"
