#!/usr/bin/env bash
# prep_figdata.sh [A|B]
# Rebuilds every derived input the publication-figure scripts need, into
# $MINDLOCK_ROOT/figures/figdata/<V>/ so they PERSIST (the originals lived in a
# session scratch dir and were lost).
#
# DISPLAY TEMPLATE: ch2better.nii.gz, not an MNI152 average. std_brain.nii.gz used to
# be the MNI152NLin2009cAsym group-average template downsampled onto the coarse
# functional analysis grid (90x112x50 @ 1.688mm) so it was pixel-aligned with the
# overlays. Two separate things made that look soft: (1) a nonlinear GROUP AVERAGE
# has individual gyral folding blurred out of it by construction, and (2) forcing the
# background DOWN to the coarse functional grid throws away detail a display template
# actually has. ch2better.nii.gz is a single-subject anatomy (a Colin27 derivative;
# Holmes et al., 1998 — the contrast-enhanced render MRIcron/MRIcroGL ship for
# exactly this purpose) at its own native 301x370x316 @ 0.5mm, already skull-stripped
# and MNI-aligned. Overlays are now resampled UP onto ITS grid instead — see
# resample_hires() below — which is the direction that doesn't lose information.
# Verified before adopting: 85.8% mask-overlap with the previous template's brain
# footprint at matched resolution, plus a visual check that ventricles/sulci/overlay
# all land in the anatomically correct place with no offset.
#
# Produces:
#   std_brain.nii.gz    ch2better, native 0.5mm (display background)
#   H1_pos_t / H1_neg_t thresholded t-maps (TFCE pcorr<.05) for Figure 2, on std_brain's grid
#   H2_sig_t            Anal>Dec (negative tail) thresholded t-map for Figure 3, on std_brain's grid
#   react_mask_Anal     analytic-reactivity territory (binary) for Figure 4 blue layer
#   rum_t               rumination x analytic-reactivity slope t, uncorr p<.01, for Figure 4 hot layer
#   roi/subjects.txt    subject order of the cope4d stacks (= design.keep)
#   roi/H2roi_c{3..8}   per-subject mean cope in the H2 cluster (Figure 3 panels B/C)
#   roi/sph1_c4.txt     per-subject analytic reactivity in the 6mm L-insula sphere (Figure 4 scatter)
#
# All numeric/ROI extraction below (H2roi_mask, the L-insula sphere, fslmeants) stays
# on the ORIGINAL functional grid ($REF) throughout -- those are statistics, not
# pictures, and must not be resampled.
#
# MODEL=<B|C> switches the source to the alternative first-level models
# (run_model_bc.sh): group_model<M>/<V> -> figures/figdata/model<M>/<V>. Those group
# dirs deliberately contain ONLY H1 and H2, so the Figure 4 layers and the ROI
# extracts are skipped there — they have no source, and inventing one from the
# registered maps would silently mix models inside one figure.
set -euo pipefail
V="${1:-A}"
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
. "$SCRIPTDIR/config.sh"
MODEL="${MODEL:-}"
if [ -n "$MODEL" ]; then
  G="$MINDLOCK_ROOT/group_model$MODEL/$V"
  FD="$MINDLOCK_ROOT/figures/figdata/model$MODEL/$V"
else
  G="$MINDLOCK_ROOT/group/$V"
  FD="$MINDLOCK_ROOT/figures/figdata/$V"
fi
[ -d "$G" ] || { echo "no such group dir: $G" >&2; exit 1; }
mkdir -p "$FD/roi"

REF="$G/H1_SuiVsNeu/cope4d.nii.gz"

# --- display template: ch2better, fetched once and cached locally (not tracked in
#     git -- see Atlas/, also gitignored, for the existing convention on this) ---
CH2B="$MINDLOCK_ROOT/figures/figdata/ch2better.nii.gz"
CH2B_URL="https://raw.githubusercontent.com/CVL-dev/Neuroimaging/master/MRICRON/2012.12.27/binaries/mricron/2012.12.27/templates/ch2better.nii.gz"
if [ ! -s "$CH2B" ]; then
  echo "   fetching ch2better.nii.gz (one-off, cached at figures/figdata/ch2better.nii.gz)"
  mkdir -p "$(dirname "$CH2B")"
  curl -sL "$CH2B_URL" -o "$CH2B"
  gzip -t "$CH2B" || { echo "   ERROR: ch2better download failed or is corrupt" >&2; rm -f "$CH2B"; exit 1; }
fi

echo "== variant $V -> $FD"

# --- background: ch2better at its own native 0.5mm, NOT downsampled onto the stats
#     grid. Already skull-stripped (corner and near-brain-boundary voxels verified 0). ---
cp "$CH2B" "$FD/std_brain.nii.gz"

# --- upsample a map already on the coarse functional grid onto std_brain's grid.
#     Nearest-neighbour, deliberately: these maps are already thresholded/discrete,
#     and trilinear would invent smooth gradients the statistics don't have. ---
resample_hires () {  # <in> <out>
  flirt -in "$1" -ref "$FD/std_brain.nii.gz" -applyxfm -usesqform -interp nearestneighbour -out "$2"
}

# --- thresholded stat maps (TFCE pFWE < PFWE_TAIL per tail, from config.sh; corrp_thr
#     sits half a permutation step above 1 - PFWE_TAIL because `fslmaths -thr` is
#     inclusive). Thresholding happens AT THE NATIVE FUNCTIONAL GRID, before upsampling
#     for display -- doing it after would let interpolation blur voxels across the
#     threshold and change which voxels count as significant. ---
THR=$(corrp_thr)
echo "   corrp threshold: $THR (pFWE < $PFWE_TAIL per tail)"
thr_map () {  # <corrp> <tstat> <out>
  fslmaths "$1" -thr "$THR" -bin "$FD/.m"
  fslmaths "$2" -mas "$FD/.m" "$FD/.coarse"
  resample_hires "$FD/.coarse" "$3"
  echo "   $(basename "$3"): $(fslstats "$FD/.m" -V | awk '{print $1}') vox (native grid), max t=$(fslstats "$3" -R | awk '{print $2}')"
}
H1="$G/H1_SuiVsNeu/H1_SuiVsNeu"; H2="$G/H2_DecVsAnal/H2_DecVsAnal"
thr_map "${H1}_tfce_corrp_tstat1.nii.gz" "${H1}_tstat1.nii.gz" "$FD/H1_pos_t"   # Suicide > Neutral
thr_map "${H1}_tfce_corrp_tstat2.nii.gz" "${H1}_tstat2.nii.gz" "$FD/H1_neg_t"   # Neutral > Suicide
thr_map "${H2}_tfce_corrp_tstat2.nii.gz" "${H2}_tstat2.nii.gz" "$FD/H2_sig_t"   # Analytic > Decentered

# --- frame MAIN effect (unregistered, exploratory; frame_main_effect_fe.sh). Both tails
#     are kept: this is the one contrast where Decentered has its own positive map rather
#     than an absence, which is the whole reason the figure exists. Guarded because the
#     alternative-model group dirs carry H1/H2 only. ---
FR="$G/Frame_DecVsAnal/Frame_DecVsAnal"
if [ -f "${FR}_tfce_corrp_tstat1.nii.gz" ]; then
  thr_map "${FR}_tfce_corrp_tstat1.nii.gz" "${FR}_tstat1.nii.gz" "$FD/Frame_dec_t"   # Decentered > Analytic
  thr_map "${FR}_tfce_corrp_tstat2.nii.gz" "${FR}_tstat2.nii.gz" "$FD/Frame_anal_t"  # Analytic > Decentered
fi

# --- the four conditions, each against the implicit baseline (Cell_*; one-sample, both
#     tails). One SIGNED map per condition: t where either tail survives, positive =
#     activation, negative = deactivation. tstat2 is -tstat1 for these designs, so the
#     sign comes from tstat1 throughout. Guarded like the frame maps. ---
for c in Anal_Neutral Anal_Suicide Dec_Neutral Dec_Suicide; do
  CE="$G/Cell_$c/Cell_$c"
  [ -f "${CE}_tfce_corrp_tstat1.nii.gz" ] || continue
  fslmaths "${CE}_tfce_corrp_tstat1.nii.gz" -thr "$THR" -bin "$FD/.m"
  fslmaths "${CE}_tfce_corrp_tstat2.nii.gz" -thr "$THR" -bin -add "$FD/.m" -bin "$FD/.m"
  fslmaths "${CE}_tstat1.nii.gz" -mas "$FD/.m" "$FD/.coarse"
  resample_hires "$FD/.coarse" "$FD/Cell_${c}_t"
  echo "   Cell_${c}_t: $(fslstats "$FD/.coarse" -l 0 -V | awk '{print $1}') vox activated, $(fslstats "$FD/.coarse" -u 0 -V | awk '{print $1}') deactivated (native grid)"
done

if [ ! -d "$G/SE_reactivity_Anal" ]; then
  rm -f "$FD/.m.nii.gz" "$FD/.coarse.nii.gz"
  echo "   SKIP Figure 4 layers and ROI extracts — $G has H1/H2 only"
  echo "== done: $FD"
  exit 0
fi

# --- Figure 4 layers (thresholded on the native grid, upsampled for display, as above) ---
SA="$G/SE_reactivity_Anal/SE_reactivity_Anal"
fslmaths "${SA}_tfce_corrp_tstat1.nii.gz" -thr "$THR" -bin "$FD/.coarse"
resample_hires "$FD/.coarse" "$FD/react_mask_Anal"
echo "   react_mask_Anal: $(fslstats "$FD/.coarse" -V | awk '{print $1}') vox (native grid)"
RS="$G/H3_rrs_simple_Anal/H3_rrs_simple_Anal"
fslmaths "${RS}_vox_p_tstat1.nii.gz" -thr 0.99 -bin "$FD/.m"          # uncorrected voxelwise p < .01
fslmaths "${RS}_tstat1.nii.gz" -mas "$FD/.m" "$FD/.coarse"
resample_hires "$FD/.coarse" "$FD/rum_t"
echo "   rum_t: $(fslstats "$FD/.m" -V | awk '{print $1}') vox (native grid), max t=$(fslstats "$FD/rum_t" -R | awk '{print $2}')"

# --- ROI extracts -------------------------------------------------------------
# subject order of every cope4d stack (identical across the one-sample tests)
cp "$G/SE_reactivity_Anal/design.keep" "$FD/roi/subjects.txt"
echo "   subjects: $(wc -l < "$FD/roi/subjects.txt")"

# H2 cluster ROI (Analytic>Decentered, TFCE corrected) -> the 2x2 cells + reactivities
fslmaths "${H2}_tfce_corrp_tstat2.nii.gz" -thr "$THR" -bin "$FD/roi/H2roi_mask"
declare -A SRC=( [c3]="$G/SE_reactivity_Dec/cope4d.nii.gz" [c4]="$G/SE_reactivity_Anal/cope4d.nii.gz" \
                 [c5]="$G/Cell_Dec_Neutral/cope4d.nii.gz"  [c6]="$G/Cell_Dec_Suicide/cope4d.nii.gz" \
                 [c7]="$G/Cell_Anal_Neutral/cope4d.nii.gz" [c8]="$G/Cell_Anal_Suicide/cope4d.nii.gz" )
for c in c3 c4 c5 c6 c7 c8; do
  fslmeants -i "${SRC[$c]}" -m "$FD/roi/H2roi_mask" --transpose > "$FD/roi/H2roi_${c}.txt"
done
echo "   H2roi_c3..c8: $(wc -w < "$FD/roi/H2roi_c4.txt") values each"

# 6 mm sphere at the L-insula H2 native peak (MNI -35, 10, 7) -> analytic reactivity (c4)
"$FSLDIR/bin/fslpython" - "$REF" "$FD/roi/sph1" <<'PY'
import sys, numpy as np, nibabel as nib
ref, out = sys.argv[1], sys.argv[2]
img = nib.load(ref); aff = img.affine[:3,:3]; org = img.affine[:3,3]
shape = img.shape[:3]
ijk = np.round(np.linalg.inv(aff) @ (np.array([-35.,10.,7.]) - org)).astype(int)
gi, gj, gk = np.meshgrid(*[np.arange(s) for s in shape], indexing="ij")
xyz = np.stack([gi, gj, gk]).reshape(3, -1)
mm = aff @ xyz + org[:, None]
cen = aff @ ijk + org
d = np.sqrt(((mm - cen[:, None])**2).sum(0)).reshape(shape)
sph = (d <= 6.0).astype(np.uint8)
nib.save(nib.Nifti1Image(sph, img.affine), out + ".nii.gz")
print("   sphere centre voxel", ijk, "-> MNI", np.round(cen,1), "|", int(sph.sum()), "voxels")
PY
fslmeants -i "$G/SE_reactivity_Anal/cope4d.nii.gz" -m "$FD/roi/sph1" --transpose > "$FD/roi/sph1_c4.txt"
echo "   sph1_c4: $(wc -w < "$FD/roi/sph1_c4.txt") values"

rm -f "$FD/.m.nii.gz" "$FD/.coarse.nii.gz"
echo "== done: $FD"
