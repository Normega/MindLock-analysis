#!/usr/bin/env bash
# h1_tissue_nuisance.sh [A|B]
#
# The non-circular version of h1_global_control.sh.
#
# That script regressed out each participant's mean cope1 over the WHOLE analysis
# mask, which quadrupled the H1 Suicide>Neutral effect (2606 -> 10332 vox) and moved
# its peak out of white matter onto right supramarginal gyrus. The objection is that
# the covariate is the spatial mean of the very map being tested, so it necessarily
# contains some of the effect, and whole-mask regression forces each participant's
# residual map to sum to ~zero, which can impose sign structure.
#
# Here the nuisance is estimated ONLY from tissue that should carry no task effect:
# white matter and CSF, at >= 95% tissue fraction AT THE FUNCTIONAL RESOLUTION, with
# any voxel touching grey matter removed. Same logic as aCompCor, applied at the
# group stage. The covariate provably cannot contain the cortical effect of interest,
# so a surviving result is not circular.
#
# Tissue masks come from the participants' own fMRIPrep probsegs in the data's own
# space (MNI152NLin2009cAsym), not from an atlas in a different template.
#
# Reads : fmriprep/*/anat/*space-MNI152NLin2009cAsym_label-{WM,CSF,GM}_probseg.nii.gz
#         group/<V>/H1_SuiVsNeu/cope4d.nii.gz , group/<V>/group_mask.nii.gz
# Writes: group/<V>/H1_tissue_nuisance/
set -euo pipefail
V="${1:-A}"
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
. "$SCRIPTDIR/config.sh"
NPERM="${NPERM:-5000}"
G="$MINDLOCK_ROOT/group/$V"
SRC="$G/H1_SuiVsNeu"
OUT="$G/H1_tissue_nuisance"
GMASK="$G/group_mask.nii.gz"
T="${TMPDIR:-/tmp}/h1tn_$V"
mkdir -p "$OUT" "$T"

REF="$SRC/cope4d.nii.gz"
N=$(fslnvols "$REF")
echo "== H1 tissue-nuisance control, variant $V, N=$N, NPERM=$NPERM"

# --- 1. group tissue probability maps ------------------------------------------
# Averaged across participants, in 2009c anatomical space.
for tis in WM CSF GM; do
  if [ ! -s "$T/mean_$tis.nii.gz" ]; then
    mapfile -t FS < <(find "$MINDLOCK_ROOT/fmriprep" -name "*space-MNI152NLin2009cAsym_label-${tis}_probseg.nii.gz" | sort)
    echo "   averaging ${#FS[@]} $tis probsegs"
    fslmaths "${FS[0]}" "$T/acc_$tis"
    for f in "${FS[@]:1}"; do fslmaths "$T/acc_$tis" -add "$f" "$T/acc_$tis"; done
    fslmaths "$T/acc_$tis" -div "${#FS[@]}" "$T/mean_$tis"
  fi
done

# --- 2. resample to the FUNCTIONAL grid, then threshold ------------------------
# Order matters: resampling a binary mask to a coarser grid reintroduces partial
# volume. Resampling the PROBABILITY map first and thresholding afterwards means
# ">= 0.95" is a statement about tissue content of the functional voxel itself.
for tis in WM CSF GM; do
  flirt -in "$T/mean_$tis" -ref "$REF" -applyxfm -usesqform -interp trilinear \
        -out "$T/f_$tis" 2>/dev/null
done
fslmaths "$T/f_WM"  -thr 0.95 -bin "$T/wm_b"
fslmaths "$T/f_CSF" -thr 0.95 -bin "$T/csf_b"
# Anything with ANY grey-matter content is excluded outright.
fslmaths "$T/f_GM" -thr 0.05 -bin -dilF "$T/gm_excl"
fslmaths "$T/wm_b" -add "$T/csf_b" -bin -sub "$T/gm_excl" -thr 0.5 -bin -mas "$GMASK" "$OUT/nuisance_mask"

NV=$(fslstats "$OUT/nuisance_mask" -V | awk '{print $1}')
echo "   nuisance mask (WM+CSF >=95%, GM-free, within analysis mask): $NV voxels"
[ "$NV" -gt 500 ] || { echo "nuisance mask too small ($NV) — refusing to proceed" >&2; exit 1; }

# --- 3. verify it carries no cortical grey matter ------------------------------
STD="$FSLDIR/data/standard/MNI152_T1_2mm_brain"
ATL="$FSLDIR/data/atlases/HarvardOxford/HarvardOxford-cort-maxprob-thr25-2mm.nii.gz"
flirt -in "$OUT/nuisance_mask" -ref "$STD" -applyxfm -usesqform -interp nearestneighbour -out "$T/nm2" 2>/dev/null
fslmaths "$T/nm2" -thr 0.5 -bin "$T/nm2"
fslmaths "$ATL" -bin "$T/ctx"
NC=$(fslmaths "$T/nm2" -mas "$T/ctx" "$T/chk" && fslstats "$T/chk" -V | awk '{print $1}')
N2=$(fslstats "$T/nm2" -V | awk '{print $1}')
awk -v a="$NC" -v b="$N2" 'BEGIN{printf "   sanity: %.2f%% of the nuisance mask falls in HO cortical GM (want ~0)\n", 100*a/b}'

# --- 4. covariate + design -----------------------------------------------------
fslmeants -i "$REF" -m "$OUT/nuisance_mask" --transpose > "$OUT/tissue_cope1.txt"
[ "$(wc -w < "$OUT/tissue_cope1.txt")" -eq "$N" ] || { echo "covariate length != N" >&2; exit 1; }

python3 - "$OUT" "$N" <<'PY'
import sys
out, n = sys.argv[1], int(sys.argv[2])
v = [float(x) for x in open(f"{out}/tissue_cope1.txt").read().split()]
m = sum(v)/len(v); d = [x-m for x in v]
sd = (sum(x*x for x in d)/(len(d)-1))**.5
print(f"   tissue cope1: mean {m:+.4f}  sd {sd:.4f}  range [{min(v):+.4f}, {max(v):+.4f}]")
with open(f"{out}/design.mat","w") as f:
    f.write(f"/NumWaves 2\n/NumPoints {n}\n/Matrix\n")
    for x in d: f.write(f"1.000000 {x:.6f}\n")
with open(f"{out}/design.con","w") as f:
    f.write("/ContrastName1 mean_pos\n/ContrastName2 mean_neg\n")
    f.write(f"/NumWaves 2\n/NumContrasts 2\n/Matrix\n1.000000 0.000000\n-1.000000 0.000000\n")
PY
cp "$SRC/design.keep" "$OUT/design.keep" 2>/dev/null || true

# --- 5. randomise. NO -D (contrasts test the intercept; see h1_global_control.sh)
# SKIP_RANDOMISE=1 rebuilds only the report from existing maps (e.g. after a threshold change).
if [ "${SKIP_RANDOMISE:-0}" != 1 ]; then
echo "   $(date +%H:%M:%S) randomise starting"
randomise -i "$REF" -o "$OUT/H1_tissuenuis" -d "$OUT/design.mat" -t "$OUT/design.con" \
          -m "$GMASK" -T -n "$NPERM" --uncorrp
fi

# --- 6. report -----------------------------------------------------------------
THR=$(corrp_thr "$NPERM")
SUB="$FSLDIR/data/atlases/HarvardOxford/HarvardOxford-sub-maxprob-thr25-2mm.nii.gz"
fslmaths "$SUB" -thr 1 -uthr 1 -bin "$T/a"; fslmaths "$SUB" -thr 12 -uthr 12 -bin "$T/b"
fslmaths "$T/a" -add "$T/b" -bin "$T/WMa"
fslmaths "$SUB" -thr 2 -uthr 2 -bin "$T/a"; fslmaths "$SUB" -thr 13 -uthr 13 -bin "$T/b"
fslmaths "$T/a" -add "$T/b" -bin "$T/CTXa"
row () {
  local n w c t2
  fslmaths "$1" -thr "$THR" -bin "$T/s"
  n=$(fslstats "$T/s" -V | awk '{print $1}')
  if [ "$n" -eq 0 ]; then printf "  %-38s %7d vox\n" "$2" 0; return; fi
  flirt -in "$T/s" -ref "$STD" -applyxfm -usesqform -interp nearestneighbour -out "$T/s2" 2>/dev/null
  fslmaths "$T/s2" -thr 0.5 -bin "$T/s2"
  t2=$(fslstats "$T/s2" -V | awk '{print $1}')
  w=$(fslmaths "$T/s2" -mas "$T/WMa" "$T/x" && fslstats "$T/x" -V | awk '{print $1}')
  c=$(fslmaths "$T/s2" -mas "$T/CTXa" "$T/x" && fslstats "$T/x" -V | awk '{print $1}')
  awk -v l="$2" -v n="$n" -v t="$t2" -v w="$w" -v c="$c" \
    'BEGIN{printf "  %-38s %7d vox   WM %5.1f%%  cortex %5.1f%%\n", l, n, 100*w/t, 100*c/t}'
}
{
  echo "H1 tissue-nuisance control (WM+CSF only) — variant $V"
  echo "N = $N, NPERM = $NPERM, corrp > $THR. Nuisance mask = $NV voxels, GM-free."
  echo "Analysis-mask base rate: WM 31.0%, cortex 54.9%."
  echo
  echo "1. BEFORE — no covariate:"
  row "$SRC/H1_SuiVsNeu_tfce_corrp_tstat1.nii.gz" "Suicide > Neutral"
  row "$SRC/H1_SuiVsNeu_tfce_corrp_tstat2.nii.gz" "Neutral > Suicide"
  echo
  echo "2. Whole-mask global covariate (circular — h1_global_control.sh):"
  row "$G/H1_global_control/H1_globalctrl_tfce_corrp_tstat1.nii.gz" "Suicide > Neutral"
  row "$G/H1_global_control/H1_globalctrl_tfce_corrp_tstat2.nii.gz" "Neutral > Suicide"
  echo
  echo "3. WM+CSF nuisance covariate (NON-circular — this script):"
  row "$OUT/H1_tissuenuis_tfce_corrp_tstat1.nii.gz" "Suicide > Neutral"
  row "$OUT/H1_tissuenuis_tfce_corrp_tstat2.nii.gz" "Neutral > Suicide"
} | tee "$OUT/summary.txt"
echo "== H1 TISSUE NUISANCE DONE -> $OUT/summary.txt"
