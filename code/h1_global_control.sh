#!/usr/bin/env bash
# h1_global_control.sh [A|B]
#
# DIAGNOSTIC for the H1 Suicide>Neutral white-matter problem.
#
# On the corrected confounds, H1 Suicide>Neutral is 64.4% white matter against a
# 31.0% base rate in the analysis mask, while every other contrast — including
# H1 Neutral>Suicide on the same data and model — sits at or BELOW that base rate.
# A preprocessing defect cannot be direction-selective like that. The signature
# (diffuse, low-amplitude, spatially unbounded, only for the arousing condition)
# fits a condition-differential GLOBAL signal shift: breathing/heart-rate changes
# to suicidal imagery producing a whole-brain BOLD offset that TFCE rewards for
# being spatially extended. There are no physio recordings, so global signal is
# the available proxy.
#
# Test: re-run the H1 one-sample with each participant's OWN brain-wide mean
# cope1 as a nuisance covariate. This is global-signal regression done at the
# group stage — no first-level re-run.
#
#   EV1 = 1s          (the group mean; what the contrasts test)
#   EV2 = demeaned per-participant mean of cope1 over the analysis mask
#
# NOTE ON -D: group_analysis.sh passes -D for its covariate runs, which is fine
# there because those contrasts are [0 ±1] and never test the intercept. Here the
# contrasts ARE the intercept, and -D would demean the all-ones column to zero and
# destroy the test. -D is deliberately omitted; the covariate is demeaned by hand.
#
# INTERPRETATION. Regressing the map's own spatial mean out changes the question
# from "where is the response non-zero" to "where does the response EXCEED the
# brain-wide shift". That is the right question for separating focal neural signal
# from a global offset, but it is a relative test and should be reported as one.
#
# Reads : group/<V>/H1_SuiVsNeu/{cope4d,design.keep}, group/<V>/group_mask
# Writes: group/<V>/H1_global_control/
set -euo pipefail
V="${1:-A}"
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
. "$SCRIPTDIR/config.sh"
NPERM="${NPERM:-5000}"
G="$MINDLOCK_ROOT/group/$V"
SRC="$G/H1_SuiVsNeu"
OUT="$G/H1_global_control"
GMASK="$G/group_mask.nii.gz"
mkdir -p "$OUT"

[ -s "$SRC/cope4d.nii.gz" ] || { echo "missing $SRC/cope4d.nii.gz" >&2; exit 1; }
N=$(fslnvols "$SRC/cope4d.nii.gz")
echo "== H1 global-signal control, variant $V, N=$N, NPERM=$NPERM"

# --- the covariate: per-participant brain-wide mean of cope1 --------------------
fslmeants -i "$SRC/cope4d.nii.gz" -m "$GMASK" --transpose > "$OUT/global_cope1.txt"
[ "$(wc -w < "$OUT/global_cope1.txt")" -eq "$N" ] || { echo "covariate length != N" >&2; exit 1; }

python3 - "$OUT" "$N" <<'PY'
import sys
out, n = sys.argv[1], int(sys.argv[2])
v = [float(x) for x in open(f"{out}/global_cope1.txt").read().split()]
m = sum(v)/len(v)
d = [x - m for x in v]
sd = (sum(x*x for x in d)/(len(d)-1))**.5
print(f"   global cope1: mean {m:+.4f}  sd {sd:.4f}  range [{min(v):+.4f}, {max(v):+.4f}]")
with open(f"{out}/design.mat","w") as f:
    f.write(f"/NumWaves 2\n/NumPoints {n}\n/Matrix\n")
    for x in d:
        f.write(f"1.000000 {x:.6f}\n")
with open(f"{out}/design.con","w") as f:
    f.write("/ContrastName1 mean_pos\n/ContrastName2 mean_neg\n")
    f.write(f"/NumWaves 2\n/NumContrasts 2\n/Matrix\n")
    f.write("1.000000 0.000000\n-1.000000 0.000000\n")
PY
cp "$SRC/design.keep" "$OUT/design.keep" 2>/dev/null || true

# --- randomise. NO -D (see header). --------------------------------------------
# SKIP_RANDOMISE=1 rebuilds only the report from existing maps (e.g. after a threshold change).
if [ "${SKIP_RANDOMISE:-0}" != 1 ]; then
echo "   $(date +%H:%M:%S) randomise starting"
randomise -i "$SRC/cope4d.nii.gz" -o "$OUT/H1_globalctrl" \
          -d "$OUT/design.mat" -t "$OUT/design.con" \
          -m "$GMASK" -T -n "$NPERM" --uncorrp
fi

# --- report: extent and tissue composition, old vs new -------------------------
THR=$(corrp_thr "$NPERM")
STD="$FSLDIR/data/standard/MNI152_T1_2mm_brain"
SUB="$FSLDIR/data/atlases/HarvardOxford/HarvardOxford-sub-maxprob-thr25-2mm.nii.gz"
T="${TMPDIR:-/tmp}/h1gc_$V"; mkdir -p "$T"
fslmaths "$SUB" -thr 1 -uthr 1 -bin "$T/a"; fslmaths "$SUB" -thr 12 -uthr 12 -bin "$T/b"
fslmaths "$T/a" -add "$T/b" -bin "$T/WM"
fslmaths "$SUB" -thr 2 -uthr 2 -bin "$T/a"; fslmaths "$SUB" -thr 13 -uthr 13 -bin "$T/b"
fslmaths "$T/a" -add "$T/b" -bin "$T/CTX"

row () {  # <corrp map> <label>
  local n w c
  fslmaths "$1" -thr "$THR" -bin "$T/s"
  n=$(fslstats "$T/s" -V | awk '{print $1}')
  if [ "$n" -eq 0 ]; then printf "  %-40s %7d vox\n" "$2" 0; return; fi
  flirt -in "$T/s" -ref "$STD" -applyxfm -usesqform -interp nearestneighbour -out "$T/s2" 2>/dev/null
  fslmaths "$T/s2" -thr 0.5 -bin "$T/s2"
  local t2=$(fslstats "$T/s2" -V | awk '{print $1}')
  w=$(fslmaths "$T/s2" -mas "$T/WM" "$T/x" && fslstats "$T/x" -V | awk '{print $1}')
  c=$(fslmaths "$T/s2" -mas "$T/CTX" "$T/x" && fslstats "$T/x" -V | awk '{print $1}')
  awk -v l="$2" -v n="$n" -v t="$t2" -v w="$w" -v c="$c" \
    'BEGIN{printf "  %-40s %7d vox (native)  %6d @2mm   WM %5.1f%%  cortex %5.1f%%\n", l, n, t, 100*w/t, 100*c/t}'
}

{
  echo "H1 global-signal control — variant $V"
  echo "Generated by code/h1_global_control.sh; N = $N, NPERM = $NPERM, corrp > $THR."
  echo "Analysis-mask base rate: WM 31.0%, cortex 54.9%."
  echo
  echo "BEFORE (no global covariate) — group/$V/H1_SuiVsNeu/:"
  row "$SRC/H1_SuiVsNeu_tfce_corrp_tstat1.nii.gz" "Suicide > Neutral"
  row "$SRC/H1_SuiVsNeu_tfce_corrp_tstat2.nii.gz" "Neutral > Suicide"
  echo
  echo "AFTER (brain-wide mean cope1 regressed out):"
  row "$OUT/H1_globalctrl_tfce_corrp_tstat1.nii.gz" "Suicide > Neutral"
  row "$OUT/H1_globalctrl_tfce_corrp_tstat2.nii.gz" "Neutral > Suicide"
} | tee "$OUT/summary.txt"
echo "== H1 GLOBAL CONTROL DONE -> $OUT/summary.txt"
