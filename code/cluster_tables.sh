#!/usr/bin/env bash
# cluster_tables.sh <A|B>
# Manuscript cluster tables for the significant group results (TFCE-corrected, pcorr<.05).
# For each contrast: connected clusters within the TFCE-significant mask, with size, peak t,
# peak MNI coordinate, and Harvard-Oxford label. Data are MNI152NLin2009cAsym; maps are
# resampled to MNI152 2mm (sform affine) so coordinates/labels use the HO atlas space.
set -uo pipefail
V="${1:-A}"
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
. "$SCRIPTDIR/config.sh"
# GROUPBASE is env-overridable so the alternative first-level models (run_model_bc.sh)
# can be tabulated with the same code and the same atlas space. Unset, it resolves
# exactly as before.
GROUPBASE="${GROUPBASE:-$MINDLOCK_ROOT/group}"
G="$GROUPBASE/$V"
STD="$FSLDIR/data/standard/MNI152_T1_2mm_brain"
TMP="${TMPDIR:-/tmp}/ctab_$(basename "$GROUPBASE")_$V"; mkdir -p "$TMP"
MINEXT=10   # drop clusters < 10 (2mm) voxels

# Minimum separation between reported local maxima, in mm.
#
# WHY THIS EXISTS: on the corrected confounds the H2 territory merges into a
# SINGLE 26 519-voxel cluster, so a table of connected clusters names one peak and
# says nothing about the rest of it. Reporting local maxima at a fixed minimum
# separation is the standard remedy (FSL `cluster --olmax --peakdist`; SPM reports
# up to 3 maxima >= 8 mm apart) and it recovers, within the one cluster, the same
# regions that were separate clusters before the fix.
#
# NOT a re-thresholding: raising the height threshold until a blob splits would
# describe the map at a height at which nothing was corrected. TFCE significance is
# defined by the TFCE statistic over all heights, not at any one of them, so
# sub-blobs produced that way are not corrected clusters and must not be reported
# as such. Local maxima make no inferential claim beyond the parent cluster's.
PEAKDIST="${PEAKDIST:-15}"

# Significance threshold on the randomise corrp (1-p) maps.
# "pcorr < .05" means corrp > 0.95 STRICTLY, but fslmaths -thr is >= , so a plain
# -thr 0.95 also admits voxels sitting exactly on corrp = 0.95 (i.e. p == .05).
# corrp is quantised at 1/NPERM, so threshold half a step above 0.95: that excludes
# the 0.95 level and includes the next one up. NPERM must match group_analysis.sh.
NPERM="${NPERM:-5000}"
THR=$(awk -v n="$NPERM" 'BEGIN{printf "%.6f", 0.95 + 0.5/n}')

# contrast: <testdir>:<tail>:<label>
# CONTRASTS_OVERRIDE is env-settable (semicolon-separated entries of the same form) so
# exploratory maps outside the registered set — e.g. the unregistered frame main effect
# in group/<V>/Frame_DecVsAnal — get tabulated by identical code in identical atlas space,
# rather than by a forked copy of the labelling logic. Unset, the registered set below runs.
if [ -n "${CONTRASTS_OVERRIDE:-}" ]; then
  mapfile -t CONTRASTS < <(printf '%s\n' "$CONTRASTS_OVERRIDE" | tr ';' '\n' | grep -v '^[[:space:]]*$')
else
CONTRASTS=(
  "H1_SuiVsNeu:1:H1  Suicide > Neutral"
  "H1_SuiVsNeu:2:H1  Neutral > Suicide"
  "H2_DecVsAnal:2:H2  Analytic > Decentered (reactivity)"
  "SE_reactivity_Anal:1:Simple  Suicide>Neutral WITHIN Analytic"
  "SE_reactivity_Dec:2:Simple  Neutral>Suicide WITHIN Decentered"
)
fi
q(){ atlasquery -a "$1" -c "$2,$3,$4" 2>/dev/null | sed 's/.*<\/b><br>//; s/.*Atlas//'; }
holabel(){ # x y z -> nearest gray-matter label (peak, else search out to 8mm; flag if none)
  local x="$1" y="$2" z="$3"
  local c=$(q "Harvard-Oxford Cortical Structural Atlas" "$x" "$y" "$z")
  if [ -n "$c" ] && ! echo "$c" | grep -qi 'No label found'; then echo "$(echo "$c"|cut -d, -f1-2)"; return; fi
  local s=$(q "Harvard-Oxford Subcortical Structural Atlas" "$x" "$y" "$z")
  if echo "$s" | grep -qiE 'Thalamus|Putamen|Pallidum|Caudate|Hippocampus|Amygdala|Accumbens|Brain-Stem'; then
    echo "$(echo "$s"|cut -d, -f1)"; return; fi
  # peak in WM/CSF: search nearest cortical GM outward
  for d in 4 8; do for off in "$d 0 0" "-$d 0 0" "0 $d 0" "0 -$d 0" "0 0 $d" "0 0 -$d"; do
    set -- $off; local nc=$(q "Harvard-Oxford Cortical Structural Atlas" $((x+$1)) $((y+$2)) $((z+$3)))
    if [ -n "$nc" ] && ! echo "$nc" | grep -qi 'No label found'; then echo "near $(echo "$nc"|cut -d, -f1) (${d}mm)"; return; fi
  done; done
  echo "*** REVIEW: predominantly white matter ***"
}
for entry in "${CONTRASTS[@]}"; do
  test="${entry%%:*}"; rest="${entry#*:}"; tail="${rest%%:*}"; label="${rest#*:}"
  corrp="$G/$test/${test}_tfce_corrp_tstat${tail}.nii.gz"
  tstat="$G/$test/${test}_tstat${tail}.nii.gz"
  [ -f "$corrp" ] || { echo "### $label — (missing)"; continue; }
  # significant mask (native) -> 2mm ; tstat -> 2mm ; masked t
  fslmaths "$corrp" -thr "$THR" -bin "$TMP/sig"
  flirt -in "$TMP/sig" -ref "$STD" -applyxfm -usesqform -interp nearestneighbour -out "$TMP/sig2" 2>/dev/null
  flirt -in "$tstat"  -ref "$STD" -applyxfm -usesqform -interp trilinear         -out "$TMP/t2"  2>/dev/null
  fslmaths "$TMP/t2" -mas "$TMP/sig2" "$TMP/mt"
  nsig=$(fslstats "$TMP/mt" -l 0.0001 -V | awk '{print $1}')
  echo ""
  echo "### $label   (TFCE pcorr<.05; $nsig voxels @2mm)"
  printf "   %-8s %-7s  %-16s  %s\n" "k(vox)" "peak t" "peak MNI (x y z)" "Harvard-Oxford"
  # 'lmax' rows are local maxima INSIDE the cluster printed above them, >= PEAKDIST mm
  # apart. They carry no extent of their own, hence no k. The leading token is
  # deliberately non-numeric so readers keyed on the k column skip them.
  cluster -i "$TMP/mt" -t 0.0001 --mm --minextent="$MINEXT" \
          --olmax="$TMP/lmax.txt" --peakdist="$PEAKDIST" 2>/dev/null \
   | awk 'NR>1{print $1"\t"$2"\t"$3"\t"$4"\t"$5"\t"$6}' \
   | while IFS=$'\t' read -r idx k mx x y z; do
       lab=$(holabel "$x" "$y" "$z")
       printf "   %-8s %-7.2f  %4s %4s %4s      %s\n" "$k" "$mx" "$x" "$y" "$z" "$lab"
       # The cluster's own peak is also its top local maximum — skip that repeat.
       awk -v c="$idx" 'NR>1 && $1==c {print $2"\t"$3"\t"$4"\t"$5}' "$TMP/lmax.txt" \
        | while IFS=$'\t' read -r lv lx ly lz; do
            [ "$lx" = "$x" ] && [ "$ly" = "$y" ] && [ "$lz" = "$z" ] && continue
            llab=$(holabel "$lx" "$ly" "$lz")
            printf "   %-8s %-7.2f  %4s %4s %4s      %s\n" "lmax" "$lv" "$lx" "$ly" "$lz" "$llab"
          done
     done
done
