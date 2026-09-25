#!/usr/bin/env bash
# rerun_n56_parcels.sh — AAL90 parcel timeseries at N=56, both bands.
#
#   bp0.01-0.1  -> aal90_nbs.py, aal90_tfnbs.py, aal90_mode_matrix.py
#   bp0.04-0.07 -> LEiDA (leida_segments.py and everything downstream)
#
# HAZARD, per extract_network_ts.py's own warning: --parcels changes WHAT is extracted
# but NOT where it goes. Without a matching --outroot it writes 90-parcel files into the
# 7-network directory, and with --force it would destroy the network timeseries that
# every H4/H5 result depends on. --outroot is passed explicitly on both calls below.
#
# Parcellation was rebuilt against the N=56 group mask (161984 vox) on 2026-08-31, so
# these are re-extracted for ALL subjects, not just sub-093.
set -uo pipefail
cd /media/normega/BigStore/Mindlock
export MINDLOCK_ROOT=/media/normega/BigStore/Mindlock
export FSLDIR="$HOME/fsl"; . "$FSLDIR/etc/fslconf/fsl.sh" 2>/dev/null
export PATH="$FSLDIR/share/fsl/bin:$PATH"
OUT="$MINDLOCK_ROOT/group/leida/parcel_ts_task"
PARC="$MINDLOCK_ROOT/Atlas/aal90/aal90_cov.nii.gz"
for BAND in "0.01 0.10" "0.04 0.07"; do
  echo "##### parcels band $BAND  $(date '+%F %T')"
  python3 code/extract_network_ts.py --force --nproc 8 \
      --parcels "$PARC" --outroot "$OUT" --band $BAND 2>&1 \
    || { echo "##### FAILED: parcels band $BAND"; exit 1; }
done
echo "##### PARCELS DONE $(date '+%F %T')"
