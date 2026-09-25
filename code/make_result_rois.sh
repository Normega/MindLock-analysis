#!/usr/bin/env bash
# make_result_rois.sh [A]
#
# Builds and PERSISTS every ROI the reliability / selection-bias analyses need, into
# group/roi/. Small binary masks on the stats grid; the .nii.gz are gitignored but the
# script that makes them is not, so they are reproducible.
#
# WHY THIS EXISTS. reliability_icc.R pointed its one independent ROI at
# /tmp/icc/ins_native.nii.gz. That file survived only because the box had not rebooted,
# and the script does `ROIS <- ROIS[file.exists(...)]` — so on a fresh boot it would have
# silently dropped the independent ROI and written a table containing ONLY the two
# circular ones, with no warning. That is the same failure that lost the SVC masks (see
# the note on svc_covariates.sh in HANDOFF §6). Same fix: build them somewhere real.
#
# TWO KINDS OF ROI, and the distinction is the whole point:
#
#   CIRCULAR (functional) — the corrected cluster from a group test. Reliability measured
#     here is optimistic, because the voxels were chosen for showing the effect. These
#     are the right numbers to quote when asking "how reliable was the measure the
#     published analysis actually used".
#
#   INDEPENDENT (anatomical) — a Harvard-Oxford parcel covering the same territory,
#     defined without reference to any contrast. These are the right numbers to quote as
#     an unbiased estimate, and the gap between the two IS the selection bias.
#
# SPACE CAVEAT. Harvard-Oxford is MNI152NLin6; the stats grid is MNI152NLin2009cAsym.
# The parcels are brought over by sform (`flirt -applyxfm -usesqform`), which is the same
# approximation cluster_tables.sh makes in the other direction, and is good to a few mm.
# Acceptable for a multi-thousand-voxel anatomical parcel; it would NOT be acceptable for
# a small sphere, so do not add one here without warping properly.
#
# Hemisphere comes from the HO SUBCORTICAL atlas (2 = Left Cerebral Cortex, 13 = Right),
# not from voxel-index arithmetic on the template — the cortical atlas is unlateralised.
set -euo pipefail
V="${1:-A}"
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
. "$SCRIPTDIR/config.sh"
NPERM="${NPERM:-5000}"
THR=$(awk -v n="$NPERM" 'BEGIN{printf "%.6f", 0.95 + 0.5/n}')
G="$MINDLOCK_ROOT/group/$V"
OUT="$MINDLOCK_ROOT/group/roi"
REF="$G/group_mask.nii.gz"
T="${TMPDIR:-/tmp}/mkroi.$$"
mkdir -p "$OUT" "$T"
trap 'rm -rf "$T"' EXIT

CORT="$FSLDIR/data/atlases/HarvardOxford/HarvardOxford-cort-maxprob-thr25-2mm.nii.gz"
SUB="$FSLDIR/data/atlases/HarvardOxford/HarvardOxford-sub-maxprob-thr25-2mm.nii.gz"
for f in "$CORT" "$SUB" "$REF"; do [ -f "$f" ] || { echo "missing $f" >&2; exit 1; }; done

echo "== ROIs for variant $V -> $OUT   (corrp > $THR)"

# --- circular: corrected clusters --------------------------------------------
# <name> <corrp map> <description>
circ () {
  local name="$1" map="$2"
  [ -f "$map" ] || { echo "   SKIP $name — no $map"; return; }
  fslmaths "$map" -thr "$THR" -bin "$OUT/$name"
  echo "   $name (circular): $(fslstats "$OUT/$name" -V | awk '{print $1}') vox"
}
circ h1_cluster   "$G/H1_SuiVsNeu/H1_SuiVsNeu_tfce_corrp_tstat1.nii.gz"
circ h1_neg_cluster "$G/H1_SuiVsNeu/H1_SuiVsNeu_tfce_corrp_tstat2.nii.gz"
circ h2_cluster   "$G/H2_DecVsAnal/H2_DecVsAnal_tfce_corrp_tstat2.nii.gz"
circ xh4_cluster  "$G/X_H4conn_on_H2/X_H4conn_tfce_corrp_tstat1.nii.gz"

# --- independent: Harvard-Oxford parcels -------------------------------------
# lbl <out> <atlas> <"i j k..."> [side]   side = L|R|"" (both)
lbl () {
  local name="$1" atlas="$2" ids="$3" side="${4:-}"
  fslmaths "$atlas" -mul 0 "$T/acc"
  for i in $ids; do
    fslmaths "$atlas" -thr "$i" -uthr "$i" -bin "$T/one"
    fslmaths "$T/acc" -add "$T/one" -bin "$T/acc"
  done
  if [ -n "$side" ]; then
    local h; [ "$side" = "L" ] && h=2 || h=13
    fslmaths "$SUB" -thr "$h" -uthr "$h" -bin "$T/hemi"
    fslmaths "$T/acc" -mas "$T/hemi" "$T/acc"
  fi
  # MNI152 2mm -> stats grid, then re-binarise (nearest neighbour can still blur at
  # the edge after resampling into an anisotropic 1.688 x 1.688 x 3.4 mm grid).
  flirt -in "$T/acc" -ref "$REF" -applyxfm -usesqform -interp nearestneighbour \
        -out "$T/nat" 2>/dev/null
  fslmaths "$T/nat" -thr 0.5 -bin -mas "$REF" "$OUT/$name"
  echo "   $name (independent): $(fslstats "$OUT/$name" -V | awk '{print $1}') vox"
}
# 2 = Insular Cortex. Bilateral, matching the ROI the published table already used
# (that mask's COG sat at x = -0.02 mm, i.e. on the midline).
lbl ins_anat        "$CORT" "2"
# 17 Postcentral + 18 Superior Parietal Lobule, LEFT — the X_H4conn cluster's territory
# (peak -42, -34, 48, labelled 33% postcentral / 17% SPL).
lbl spl_postc_L_anat "$CORT" "17 18" L
# 19/20 Supramarginal (ant/post) + 21 Angular — the cortical territory H1 Suicide>Neutral
# occupies once model B's timing flexibility recovers it. Bilateral: H1's parietal
# clusters are left angular AND right supramarginal.
lbl smg_ang_anat    "$CORT" "19 20 21"

echo "== done -> $OUT"
