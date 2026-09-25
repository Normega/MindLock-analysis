#!/usr/bin/env bash
# caren_networks.sh [PFCDEF]
# Builds the CAREN network masks for H4/H5 on the analysis grid.
#
#   PFCDEF = strict (default) | acc | wide
#     strict : AAL frontal-lobe regions only (no precentral/SMA/insula)  <- recommended
#     acc    : strict + pregenual ACC (ACC_pre_L/R)
#     wide   : acc + Insula + Supp_Motor_Area
#
# Source atlas: Atlas/caren/ (Doucet, Lee & Frangou, HBM 2019). RSN01=SAL, RSN02=ECN,
# RSN03=SMN, RSN04=DMN, RSN05=VIS (confirmed against CAREN_byRegions_AAL.xlsx).
#
# NOTE ON SPACE: CAREN is distributed in MNI152 2mm (79x95x79 for the network masks,
# 91x109x91 for the per-AAL-region files); our data are MNI152NLin2009cAsym on a
# 90x112x50 @ 1.688x1.688x3.4 grid. We resample by sform (`flirt -applyxfm -usesqform`,
# nearest-neighbour), the same approach already used for Harvard-Oxford in
# roi_covariate.sh. The 2009c-vs-MNI152 template difference is a known, small
# limitation and is recorded in the deviations file.
#
# Outputs -> group/connectivity/masks/
#   net_{SAL,ECN,SMN,DMN,VIS}.nii.gz        whole networks, analysis grid
#   net_{DMN,ECN}_pfc.nii.gz                prefrontal restriction (H4)
#   *_cov.nii.gz                            the same masks AND-ed with the group mask
#   coverage.txt                            voxel counts + functional coverage report
set -euo pipefail
PFCDEF="${1:-strict}"
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
. "$SCRIPTDIR/config.sh"

ATL="$MINDLOCK_ROOT/Atlas/caren"
REG="$ATL/CAREN_byAALRegion"
# OUT/REF/GMASK are overridable so the same atlas->grid resampling can target a
# different acquisition grid without a second resampling step. E2 needs this: the
# resting-state runs are 65x80x68 @ 2.4mm iso, not the task grid 90x112x50.
# Defaults are the task/analysis grid — unchanged for H4/H5.
OUT="${OUT:-$MINDLOCK_ROOT/group/connectivity/masks}"
REF="${REF:-$MINDLOCK_ROOT/group/A/H1_SuiVsNeu/cope4d.nii.gz}"
GMASK="${GMASK:-$MINDLOCK_ROOT/group/A/group_mask.nii.gz}"
mkdir -p "$OUT"
[ -d "$ATL" ] || { echo "CAREN atlas not found at $ATL" >&2; exit 1; }

RPT="$OUT/coverage.txt"
: > "$RPT"
say () { echo "$*" | tee -a "$RPT"; }

say "CAREN networks on the analysis grid   (PFC definition: $PFCDEF)"
say "ref grid: $(basename "$REF")   group mask: $(fslstats "$GMASK" -V | awk '{print $1}') vox"
say ""

resample () {  # <in> <outbase>
  flirt -in "$1" -ref "$REF" -applyxfm -usesqform -interp nearestneighbour -out "$2" 2>/dev/null
  fslmaths "$2" -thr 0.5 -bin "$2"
}

report () {  # <maskbase> <label>
  local n cov pct
  fslmaths "$1" -mas "$GMASK" "${1}_cov"
  n=$(fslstats "$1" -V | awk '{print $1}')
  cov=$(fslstats "${1}_cov" -V | awk '{print $1}')
  pct=$(awk -v a="$cov" -v b="$n" 'BEGIN{printf "%.1f", (b>0? 100*a/b : 0)}')
  printf "  %-14s %6d vox -> %6d in functional coverage (%s%%)\n" "$2" "$n" "$cov" "$pct" | tee -a "$RPT"
}

# ---- whole networks -----------------------------------------------------------
say "Whole networks:"
declare -A NET=( [SAL]=CAREN1_SAL [ECN]=CAREN2_ECN [SMN]=CAREN3_SMN [DMN]=CAREN4_DMN [VIS]=CAREN5_VIS )
for k in SAL ECN SMN DMN VIS; do
  resample "$ATL/${NET[$k]}.nii" "$OUT/net_$k"
  report "$OUT/net_$k" "$k"
done

# ---- prefrontal restriction of DMN and ECN (H4) --------------------------------
# AAL3 indices per PFC definition (from Atlas/caren/CAREN_regions.csv).
FRONTAL="3 4 5 6 7 8 9 10 11 12 19 20 21 22 23 24 28 29 30 31 32"   # Frontal_* , Rectus, OFC*
ACC="153 154"                                                           # ACC_pre_L/R
EXTRA="33 34 15 16"                                                     # Insula_L/R, SMA_L/R
case "$PFCDEF" in
  strict) IDX="$FRONTAL" ;;
  acc)    IDX="$FRONTAL $ACC" ;;
  wide)   IDX="$FRONTAL $ACC $EXTRA" ;;
  *) echo "unknown PFCDEF: $PFCDEF" >&2; exit 1 ;;
esac

say ""
say "Prefrontal restriction (definition=$PFCDEF, AAL indices: $(echo $IDX | tr ' ' ',')):"
declare -A RSN=( [DMN]=RSN04 [ECN]=RSN02 )
for k in DMN ECN; do
  acc=""; used=0
  for i in $IDX; do
    f=$(printf "%s/%s/CAREN_%s_AAL_Reg%02d.nii" "$REG" "${RSN[$k]}" "${RSN[$k]}" "$i")
    [ -f "$f" ] || f=$(printf "%s/%s/CAREN_%s_AAL_Reg%d.nii" "$REG" "${RSN[$k]}" "${RSN[$k]}" "$i")
    [ -f "$f" ] || continue
    used=$((used+1))
    if [ -z "$acc" ]; then fslmaths "$f" -bin "$OUT/.acc_$k"; else fslmaths "$OUT/.acc_$k" -add "$f" -bin "$OUT/.acc_$k"; fi
    acc=1
  done
  [ -n "$acc" ] || { echo "no PFC regions found for $k" >&2; exit 1; }
  say "  $k: $used AAL regions matched"
  resample "$OUT/.acc_$k" "$OUT/net_${k}_pfc"
  report "$OUT/net_${k}_pfc" "${k}_pfc"
  rm -f "$OUT/.acc_$k.nii.gz"
done

# ---- sanity: the pairs H4/H5 actually test ------------------------------------
say ""
say "Pair overlap (should be ~0 — networks must be disjoint for a between-network r):"
for pair in "net_DMN_pfc net_ECN_pfc DMNpfc:ECNpfc" "net_SMN net_SAL SMN:SAL" "net_VIS net_SAL VIS:SAL"; do
  set -- $pair
  fslmaths "$OUT/$1" -mul "$OUT/$2" "$OUT/.ov"
  say "  $3: $(fslstats "$OUT/.ov" -V | awk '{print $1}') shared voxels"
done
rm -f "$OUT/.ov.nii.gz"
say ""
say "masks in $OUT"
