#!/usr/bin/env bash
# group_cluster_alt.sh <A|B> [NPERM] [tests...]
# Registered SECONDARY correction: "cluster correction (FDR<.05) with voxel-forming p<.001".
# FSL has no native cluster-level FDR, so this uses PERMUTATION cluster inference (randomise),
# reporting BOTH cluster-extent (-c) and cluster-mass (-C) FWE-corrected cluster p<.05, with a
# forming threshold of t=3.232 (p<.001 one-tailed, df~54). Cluster-FWE is at least as strict as
# the registered cluster-FDR q<.05, so any surviving cluster also satisfies the registration.
# Reuses each test's already-merged cope4d + design.mat/con from group_analysis.sh.
set -uo pipefail
V="${1:-A}"; NPERM="${2:-5000}"; shift 2 2>/dev/null || shift $#
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
. "$SCRIPTDIR/config.sh"
G="$MINDLOCK_ROOT/group/$V"; GMASK="$G/group_mask.nii.gz"
THR=3.232   # t, p<.001 one-tailed, df~54
TESTS=("$@"); [ ${#TESTS[@]} -eq 0 ] && TESTS=(H1_SuiVsNeu H2_DecVsAnal)

for t in "${TESTS[@]}"; do
  d="$G/$t"
  [ -f "$d/cope4d.nii.gz" ] || { echo "SKIP $t (no cope4d)"; continue; }
  echo "$(date '+%T') [$t] randomise cluster-extent(-c) + cluster-mass(-C) @t=$THR, $NPERM perms"
  randomise -i "$d/cope4d.nii.gz" -o "$d/${t}_CL" -d "$d/design.mat" -t "$d/design.con" \
            -m "$GMASK" -c "$THR" -C "$THR" -n "$NPERM" --uncorrp
done
echo "CLUSTER_ALT_DONE variant $V"
