#!/usr/bin/env bash
# group_one_test.sh <variant> <test> <cope_idx> <onesample|covariate> [covariate_name]
#
# ONE group test, so that independent tests can be farmed out in parallel. The logic is
# lifted from group_analysis.sh and must stay identical to it — same subject selection, same
# group mask, same design builder, same randomise invocation including -D on covariate tests.
# If that script's inference changes, change this one too.
#
# WHY THIS EXISTS. randomise is single-threaded, so group_analysis.sh runs one test at a time
# and leaves an otherwise idle machine at load 1.0. The tests are mutually independent, so on
# a many-core box the sequential loop is the only thing making a 15-test sweep take overnight.
#
# THE RACE THIS AVOIDS. group_analysis.sh's skip guard checks for the FINAL output file, which
# only appears when a test completes. Two processes launched over the same test list would
# therefore both see "not done" and run it concurrently, writing to the same paths. Farming
# out one test per process from a list computed ONCE, up front, is what makes parallelism safe
# here — do not simply run two copies of group_analysis.sh side by side.
#
# Respects RESROOT_BASE and GROUPBASE exactly as group_analysis.sh does, so it can target the
# alternative first-level models without touching the registered results.
set -uo pipefail
V="${1:?usage: group_one_test.sh <variant> <test> <cope> <onesample|covariate> [cov]}"
TEST="${2:?}"; CI="${3:?}"; MODE="${4:?}"; COV="${5:-}"
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
. "$SCRIPTDIR/config.sh"
NPERM="${NPERM:-5000}"
FEBASE="$RESROOT_BASE/$V"
GROUP="${GROUPBASE:-$MINDLOCK_ROOT/group}/$V"
BUILD="$SCRIPTDIR/build_group_design.py"
d="$GROUP/$TEST"
GMASK="$GROUP/group_mask.nii.gz"

[ -f "$GMASK" ] || { echo "[$TEST] no group mask at $GMASK — run group_analysis.sh once first" >&2; exit 1; }
if [ -f "$d/${TEST}_tfce_corrp_tstat2.nii.gz" ]; then
  echo "[$TEST] SKIP (already two-tailed)"; exit 0
fi
mkdir -p "$d"

mapfile -t SUBS < <(for x in "$FEBASE"/sub-*; do s=$(basename "$x"); \
  [ -f "$x/fe/cope1.feat/cope1.nii.gz" ] && echo "$s"; done | sort)
[ "${#SUBS[@]}" -lt 2 ] && { echo "[$TEST] too few subjects" >&2; exit 1; }

merge_cope () { local ci="$1" out="$2"; shift 2
  local f=(); for s in "$@"; do f+=("$FEBASE/$s/fe/cope${ci}.feat/cope1.nii.gz"); done
  fslmerge -t "$out" "${f[@]}"; }

if [ "$MODE" = "onesample" ]; then
  python3 "$BUILD" --mode onesample --subjects "${SUBS[@]}" --out "$d/design" >/dev/null
  merge_cope "$CI" "$d/cope4d.nii.gz" "${SUBS[@]}"
  N=${#SUBS[@]}
  EXTRA=()
else
  mapfile -t KEEP < <(python3 "$BUILD" --mode covariate --covariate "$COV" \
                        --subjects "${SUBS[@]}" --out "$d/design")
  kept=(${KEEP[0]})
  merge_cope "$CI" "$d/cope4d.nii.gz" "${kept[@]}"
  N=${#kept[@]}
  EXTRA=(-D)
fi
printf '%s\n' "${SUBS[@]}" > "$d/design.keep.all"

echo "[$TEST] $(date '+%H:%M:%S') start  cope$CI  N=$N  $NPERM perms"
randomise -i "$d/cope4d.nii.gz" -o "$d/$TEST" -d "$d/design.mat" -t "$d/design.con" \
          -m "$GMASK" -T -n "$NPERM" -x --uncorrp "${EXTRA[@]}" > "$d/randomise.log" 2>&1
rc=$?
if [ "$rc" -ne 0 ] || [ ! -f "$d/${TEST}_tfce_corrp_tstat2.nii.gz" ]; then
  echo "[$TEST] FAILED (rc=$rc) — see $d/randomise.log" >&2; exit 1
fi
THR=$(awk -v n="$NPERM" 'BEGIN{printf "%.6f", 0.95 + 0.5/n}')
o=""
for t in 1 2; do
  v=$(fslmaths "$d/${TEST}_tfce_corrp_tstat${t}.nii.gz" -thr "$THR" -bin "$d/.s" \
      && fslstats "$d/.s" -V | awk '{print $1}')
  o="$o tstat$t=$v"
done
rm -f "$d/.s.nii.gz"
echo "[$TEST] $(date '+%H:%M:%S') DONE  sig voxels:$o"
