#!/usr/bin/env bash
# =============================================================================
# aal90_parcels.sh — AAL-90 parcellation on an analysis grid (for LEiDA)
#
# Source atlas: MRIcron's standard AAL-116 at 1 mm (verified 2026-07-28: sform
# code 4, origin -90/-125/-71, label 1 Precentral_L CoG -40/-6/51). Labels 1-90
# are the cerebrum; 91-116 are cerebellum/vermis and are dropped, giving the
# AAL-90 used by van der Velden et al. (2026).
#
# Resamples by sform with nearest-neighbour, exactly as caren_networks.sh does
# for CAREN. NOTE: AAL is in linear MNI152 and the data are MNI152NLin2009cAsym;
# resampling without a nonlinear warp is the same approximation this project
# already accepts for CAREN (deviations C6).
#
# Env overrides (defaults = the task/analysis grid):
#   ATLAS  source AAL image          REF    grid to resample onto
#   GMASK  group functional mask     OUT    output directory
#
# Usage:  bash code/aal90_parcels.sh
#         OUT=... REF=... GMASK=... bash code/aal90_parcels.sh    # e.g. rest grid
# =============================================================================
set -uo pipefail
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
. "$SCRIPTDIR/config.sh"

ATLAS="${ATLAS:-/usr/share/mricron/templates/aal.nii.gz}"
LABELS="${LABELS:-/usr/share/mricron/templates/aal.nii.txt}"
REF="${REF:-$MINDLOCK_ROOT/group/A/H1_SuiVsNeu/cope4d.nii.gz}"
GMASK="${GMASK:-$MINDLOCK_ROOT/group/A/group_mask.nii.gz}"
OUT="${OUT:-$MINDLOCK_ROOT/Atlas/aal90}"
MINVOX="${MINVOX:-10}"     # parcels below this in functional coverage are flagged

[ -f "$ATLAS" ] || { echo "AAL atlas not found: $ATLAS" >&2; exit 1; }
mkdir -p "$OUT"
RPT="$OUT/coverage.txt"; : > "$RPT"
say(){ echo "$*" | tee -a "$RPT"; }

say "AAL-90 parcellation"
say "  atlas : $ATLAS"
say "  ref   : $(basename "$REF")"
say "  gmask : $(fslstats "$GMASK" -V | awk '{print $1}') vox"
say ""

# cerebrum only (1-90), then resample to the analysis grid
fslmaths "$ATLAS" -thr 1 -uthr 90 "$OUT/.aal90_1mm"
flirt -in "$OUT/.aal90_1mm" -ref "$REF" -applyxfm -usesqform \
      -interp nearestneighbour -out "$OUT/aal90" 2>/dev/null
fslmaths "$OUT/aal90" -mas "$GMASK" "$OUT/aal90_cov"
rm -f "$OUT/.aal90_1mm.nii.gz"

# per-parcel voxel counts, before and after the functional mask
say "idx  label                      vox(grid)  vox(in coverage)  pct"
nsmall=0; nempty=0
for i in $(seq 1 90); do
  name=$(awk -v i="$i" '$1==i{print $2}' "$LABELS" 2>/dev/null)
  n=$(fslstats "$OUT/aal90"     -l $((i-1)) -u $((i+1)) -V | awk '{print $1}')
  c=$(fslstats "$OUT/aal90_cov" -l $((i-1)) -u $((i+1)) -V | awk '{print $1}')
  pct=$(awk -v a="$c" -v b="$n" 'BEGIN{printf "%.0f", (b>0? 100*a/b : 0)}')
  flag=""
  [ "$c" -eq 0 ] && { flag="  *** EMPTY in coverage ***"; nempty=$((nempty+1)); }
  [ "$c" -gt 0 ] && [ "$c" -lt "$MINVOX" ] && { flag="  *** < $MINVOX vox ***"; nsmall=$((nsmall+1)); }
  printf "%-4s %-26s %9s %17s %4s%%%s\n" "$i" "${name:-?}" "$n" "$c" "$pct" "$flag" | tee -a "$RPT"
done

say ""
say "parcels: 90 requested | $nempty empty in functional coverage | $nsmall under $MINVOX vox"
say "outputs: $OUT/aal90.nii.gz (grid) , $OUT/aal90_cov.nii.gz (grid AND group mask)"
if [ "$nempty" -gt 0 ] || [ "$nsmall" -gt 0 ]; then
  say ""
  say "NOTE: parcels that are empty or tiny within functional coverage cannot yield a"
  say "      stable phase time course. Drop them from the LEiDA parcel set and record"
  say "      which were dropped -- do not let them silently contribute noise vectors."
fi
