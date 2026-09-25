#!/usr/bin/env bash
# rerun_n56_conn_gaps.sh — the connectivity outputs the N=56 pass missed.
#
# Five files under group/ were still carrying August (N=55) numbers while the manuscript
# quoted them. Two of them are worse than stale: coupling_reliability.txt was REGENERATED on
# 31 August from connectivity_per_run.csv / connectivity_halves.csv, which were themselves
# built on 3 August at N=55 — a script succeeding on stale inputs, which is the exact failure
# this project has hit before. Regenerate inputs first, then the things that read them.
#
#   connectivity_per_run.csv      build_connectivity.py --per-run
#   connectivity_halves.csv       build_connectivity.py --halves
#   coupling_reliability.txt      coupling_reliability.R      (reads both of the above)
#   full_matrix_mode_effect.txt   connectivity_full_matrix.py (the 21-pair sweep)
#   H4_alternative_accounts.txt   h4_alternative_accounts.py  (newly scripted)
#
# ORDERING MATTERS. All of these read group/connectivity/network_ts, and
# H4H5_pfc_sensitivity.sh temporarily overwrites that directory with each PFC variant before
# restoring `strict` on exit. This script therefore waits for that restore marker before it
# reads anything.
set -uo pipefail
ROOT="${MINDLOCK_ROOT:-/media/normega/BigStore/Mindlock}"
cd "$ROOT"
PFCLOG="${PFCLOG:-}"
STAMP="$(date +%Y%m%d)"
ARCH="group/connectivity/gaps_n55_$STAMP"
LOG="group/rerun_n56_conn_gaps_$STAMP.log"
exec > >(tee -a "$LOG") 2>&1

if [ -n "$PFCLOG" ]; then
  echo "waiting for the PFC sensitivity run to restore 'strict' ($PFCLOG)"
  until grep -q "canonical group/connectivity/ is 'strict' again" "$PFCLOG" 2>/dev/null; do
    sleep 60
  done
  sleep 10
  echo "strict restored at $(date '+%H:%M:%S')"
fi

# Guard: the canonical network_ts must be the strict/primary one before anything reads it.
NV=$(fslstats group/connectivity/masks/net_DMN_pfc -V | awk '{print $1}')
echo "canonical DMN_pfc mask: $NV vox (strict = 3480)"
[ "$NV" = "3480" ] || { echo "ERROR: canonical masks are NOT strict — aborting"; exit 1; }

mkdir -p "$ARCH"
for f in connectivity_per_run.csv connectivity_halves.csv full_matrix_mode_effect.txt \
         H4_alternative_accounts.txt; do
  [ -f "group/connectivity/$f" ] && cp -p "group/connectivity/$f" "$ARCH/"
done
[ -f group/coupling_reliability.txt ] && cp -p group/coupling_reliability.txt "$ARCH/"
echo "archived pre-existing versions to $ARCH"

echo "=== [1/5] connectivity_per_run.csv ==="
python3 code/build_connectivity.py --per-run | tail -5
echo "=== [2/5] connectivity_halves.csv ==="
python3 code/build_connectivity.py --halves | tail -5
echo "=== [3/5] coupling_reliability.txt ==="
Rscript code/coupling_reliability.R | tail -20
echo "=== [4/5] full_matrix_mode_effect.txt ==="
python3 code/connectivity_full_matrix.py | tail -12
echo "=== [5/5] H4_alternative_accounts.txt ==="
python3 code/h4_alternative_accounts.py | tail -25

echo "=== verification: subject counts and mtimes ==="
for f in connectivity_per_run.csv connectivity_halves.csv; do
  n=$(awk -F, 'NR>1{print $1}' "group/connectivity/$f" | sort -u | wc -l)
  echo "  $f  subjects=$n"
done
ls -l --time-style=+%Y-%m-%d\ %H:%M group/connectivity/full_matrix_mode_effect.txt \
   group/connectivity/H4_alternative_accounts.txt group/coupling_reliability.txt \
   | awk '{print "  "$6" "$7"  "$8}'
grep -m1 "^N = \|N = 5" group/connectivity/full_matrix_mode_effect.txt || true
echo "CONN GAPS DONE $(date '+%Y-%m-%d %H:%M:%S')"
