#!/usr/bin/env bash
# =============================================================================
# x_h4conn_group.sh [A|B] [NPERM] — exploratory: does the subject-level H4 effect
# moderate the H2 whole-brain interaction?
#
# EXPLORATORY AND UNREGISTERED. Added after the H4 reversal was known, so it is
# post hoc with respect to that finding and must be reported as such.
#
# Covariate: H4CONN = Fisher-z DMN_pfc:ECN_pfc, maint / med / content-collapsed,
# Decentered - Analytic (see code/make_h4conn_covariate.R). Entered against cope2,
# the Dec-Anal reactivity interaction — the same cope E2 uses.
#
# PROVENANCE. Until 2026-07-31 this analysis had NO script: group/H4conn_covariate.csv
# was produced by hand and randomise was typed at a shell (FSL/logs/x_h4conn.log
# shows the bare invocation). This script reconstructs it, mirroring E2_group.sh.
# The output prefix is X_H4conn (not the directory name) to match the original files.
#
# Prereqs: code/make_h4conn_covariate.R, code/group_analysis.sh (for group_mask)
# Usage:   bash code/x_h4conn_group.sh A 5000
# =============================================================================
set -uo pipefail
VARIANT="${1:-A}"
NPERM="${2:-5000}"
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
. "$SCRIPTDIR/config.sh"

FEBASE="$RESROOT_BASE/$VARIANT"
GROUP="$MINDLOCK_ROOT/group/$VARIANT"
BUILD="$SCRIPTDIR/build_group_design.py"
H4CSV="$MINDLOCK_ROOT/group/H4conn_covariate.csv"
GMASK="$GROUP/group_mask.nii.gz"
TEST="X_H4conn_on_H2"
PREFIX="X_H4conn"

[ -f "$H4CSV" ] || { echo "missing $H4CSV — run code/make_h4conn_covariate.R first" >&2; exit 1; }
[ -f "$GMASK" ] || { echo "missing $GMASK — run code/group_analysis.sh first" >&2; exit 1; }

mapfile -t SUBS < <(for d in "$FEBASE"/sub-*; do s=$(basename "$d"); \
  [ -f "$d/fe/cope2.feat/cope1.nii.gz" ] && echo "$s"; done | sort)
echo "variant $VARIANT: ${#SUBS[@]} subjects with FE cope2"
echo "H4CONN available for: $(( $(wc -l < "$H4CSV") - 1 )) subjects"

d="$GROUP/$TEST"; mkdir -p "$d"
if [ -f "$d/${PREFIX}_tfce_corrp_tstat2.nii.gz" ]; then
  echo "[$TEST] SKIP (exists) — remove the maps to force a re-run"; exit 0
fi

mapfile -t KEEP < <(python3 "$BUILD" --mode covariate --covariate h4conn --csv "$H4CSV" \
                      --subjects "${SUBS[@]}" --out "$d/design")
kept=(${KEEP[0]})
echo "[$TEST] N = ${#kept[@]} (complete-case on H4CONN)"

files=(); for s in "${kept[@]}"; do files+=("$FEBASE/$s/fe/cope2.feat/cope1.nii.gz"); done
fslmerge -t "$d/cope4d.nii.gz" "${files[@]}"

echo "[$TEST] randomise covariate=h4conn cope2, $NPERM perms (TFCE, two-tailed)"
randomise -i "$d/cope4d.nii.gz" -o "$d/$PREFIX" -d "$d/design.mat" -t "$d/design.con" \
          -m "$GMASK" -T -n "$NPERM" -x --uncorrp -D

echo
THR=$(corrp_thr "$NPERM")
echo "=== $TEST results (TFCE pFWE < $PFWE_TAIL per tail; corrp > $THR) ==="
for tail in 1 2; do
  f="$d/${PREFIX}_tfce_corrp_tstat${tail}.nii.gz"
  [ -f "$f" ] || continue
  printf "  tail%s (%s): %6s sig vox   peak 1-p = %s\n" "$tail" \
    "$([ $tail = 1 ] && echo 'cov+' || echo 'cov-')" \
    "$(fslstats "$f" -l "$THR" -V | awk '{print $1}')" \
    "$(fslstats "$f" -R | awk '{printf "%.4f", $2}')"
done
