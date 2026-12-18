#!/usr/bin/env bash
# beta_series_randomise.sh [A|B] [NPERM]
#
# RECONSTRUCTED 2026-09-01. beta_series_ratings.R ends by pointing at this script —
# "next: one-sample randomise on each cope4d (see code/beta_series_randomise.sh)" — but
# it was never committed, in the tree or anywhere in git history. This reproduces it from
# the archived N=55 outputs at group_n55_20260824/A/BetaSeries_*/.
#
# HOW IT WAS RECONSTRUCTED, and how to check it:
#   * randomise flags are taken verbatim from the archived randomise.log:
#       -i -o -d -t -m -T -n 5000 -x --uncorrp        (note: NO -D, unlike the
#       covariate tests, because this is a one-sample group mean with no design column
#       to demean)
#   * design.mat is /NumWaves 1 with every row 1.000000; design.grp is /NumWaves 1 with
#     every row 1; design.con is the two-tailed pair group_mean_pos [1] / group_mean_neg
#     [-1]. All three verified against the archived files.
#   * the group mask is group/<V>/group_mask.nii.gz, as in the archived invocation.
#
# beta_series_ratings.R writes cope4d.nii.gz and design.keep only; this script builds the
# design files from design.keep and runs the test. Run it AFTER beta_series_ratings.R.
#
# Variant A only in practice: the N=55 archive has no BetaSeries_* under variant B.
set -uo pipefail
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
. "$SCRIPTDIR/config.sh"
V="${1:-A}"
NPERM="${2:-5000}"
GROUP="$MINDLOCK_ROOT/group/$V"
GMASK="$GROUP/group_mask.nii.gz"
[ -f "$GMASK" ] || { echo "no group mask: $GMASK" >&2; exit 1; }

for NAME in distress vividness; do
  TEST="BetaSeries_${NAME}"
  d="$GROUP/$TEST"
  [ -f "$d/cope4d.nii.gz" ] || { echo "[$TEST] no cope4d — run beta_series_ratings.R first" >&2; continue; }
  if [ -f "$d/${TEST}_tfce_corrp_tstat2.nii.gz" ]; then
    echo "[$TEST] SKIP (already two-tailed) — move $d aside to re-run"; continue
  fi
  N=$(wc -l < "$d/design.keep")
  { echo "/NumWaves 1"; echo "/NumPoints $N"; echo "/Matrix"
    for _ in $(seq "$N"); do echo "1.000000"; done; } > "$d/design.mat"
  { echo "/NumWaves 1"; echo "/NumPoints $N"; echo "/Matrix"
    for _ in $(seq "$N"); do echo "1"; done; } > "$d/design.grp"
  { echo "/ContrastName1 group_mean_pos"; echo "/ContrastName2 group_mean_neg"
    echo "/NumWaves 1"; echo "/NumContrasts 2"; echo "/Matrix"
    echo "1.000000"; echo "-1.000000"; } > "$d/design.con"
  echo "[$TEST] randomise one-sample, N=$N, $NPERM perms (TFCE, two-tailed)"
  randomise -i "$d/cope4d.nii.gz" -o "$d/$TEST" -d "$d/design.mat" -t "$d/design.con" \
            -m "$GMASK" -T -n "$NPERM" -x --uncorrp 2>&1 | tee "$d/randomise.log"
  for tail in 1 2; do
    f="$d/${TEST}_tfce_corrp_tstat${tail}.nii.gz"
    [ -f "$f" ] && echo "   tstat$tail  $(fslstats "$f" -l "$(corrp_thr "$NPERM")" -V | awk '{print $1}') voxels (corrp > $(corrp_thr "$NPERM"))"
  done
done
echo "BETASERIES RANDOMISE DONE variant $V $(date '+%F %T')"
