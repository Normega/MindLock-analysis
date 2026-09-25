#!/usr/bin/env bash
# =============================================================================
# H4H5_pfc_sensitivity.sh — run the pre-declared acc/wide PFC sensitivity analyses
#
# Deviations item C1 pre-declares three definitions of the "prefrontal aspects"
# of DMN/ECN:  strict (PRIMARY), acc (+ pregenual ACC), wide (+ Insula + SMA).
# H4 = DMN_pfc:ECN_pfc is the only hypothesis affected — the SAL/SMN/VIS/DMN/ECN
# whole-network masks are identical across definitions, so H5a/H5b are unchanged
# by construction (they are recomputed anyway, as a consistency check).
#
# caren_networks.sh, extract_network_ts.py and build_connectivity.py all write to
# FIXED paths, so this script shuttles each variant's outputs into
# group/connectivity/variants/<variant>/ and restores `strict` as the canonical
# state on exit (including on error or interrupt).
#
# Usage:  bash code/H4H5_pfc_sensitivity.sh [acc wide]
# =============================================================================

set -euo pipefail
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="${MINDLOCK_ROOT:-$(cd "$SCRIPTDIR/.." && pwd)}"
export MINDLOCK_ROOT="$ROOT"
. "$SCRIPTDIR/config.sh"   # for fslstats in the guards below

CONN="$ROOT/group/connectivity"
VAR="$CONN/variants"
NPROC="${NPROC:-12}"
VARIANTS=("${@:-}")
[ -z "${VARIANTS[0]}" ] && VARIANTS=(acc wide)

ARTIFACTS=(masks network_ts connectivity_long.csv H4H5_results.txt H4H5_results.csv H4H5_figure.png)

if [ ! -d "$VAR/strict" ]; then
  echo "ERROR: $VAR/strict not found — the primary (strict) outputs must be" >&2
  echo "       backed up there before variants overwrite the shared paths." >&2
  exit 1
fi

restore_strict () {
  echo
  echo "==> restoring 'strict' as the canonical state"
  for a in "${ARTIFACTS[@]}"; do
    [ -e "$VAR/strict/$a" ] || continue
    rm -rf "${CONN:?}/$a"
    cp -r "$VAR/strict/$a" "$CONN/$a"
  done
  echo "    canonical group/connectivity/ is 'strict' again"
}
trap restore_strict EXIT

stash_variant () {  # <variant>
  local v="$1"
  mkdir -p "$VAR/$v"
  for a in "${ARTIFACTS[@]}"; do
    [ -e "$CONN/$a" ] || continue
    rm -rf "${VAR:?}/$v/$a"
    cp -r "$CONN/$a" "$VAR/$v/$a"
  done
}

for v in "${VARIANTS[@]}"; do
  echo
  echo "################################################################"
  echo "### PFC definition: $v"
  echo "################################################################"

  echo "--- [1/4] masks"
  bash "$SCRIPTDIR/caren_networks.sh" "$v" | tail -20
  NV=$(fslstats "$CONN/masks/net_DMN_pfc" -V | awk '{print $1}')
  echo "    DMN_pfc mask: $NV vox"

  echo "--- [2/4] network time series (--force; masks changed)"
  python3 "$SCRIPTDIR/extract_network_ts.py" --force --nproc "$NPROC" | tail -4

  # GUARD (added 2026-07-27). The whole point of a PFC variant is that DMN_pfc
  # changes. On 2026-07-26 the 'acc' pass built correct acc masks but the
  # extraction never picked them up: DMN_pfc was byte-identical to strict in
  # every row of every run, so 'acc' silently reported the strict numbers.
  # Fail loudly rather than emit a duplicate under a sensitivity label.
  # errexit/pipefail are disabled inside the guard: `find|sort|head` makes sort
  # take SIGPIPE, and a non-matching grep returns 1 — either would abort the run.
  set +e +o pipefail
  GUARD_FAIL=0
  REF=$(find "$VAR/strict/network_ts" -name '*.tsv' | sort | sed -n '1p')
  if [ -n "$REF" ]; then
    SAMP="${REF#"$VAR/strict/network_ts/"}"
    CUR="$CONN/network_ts/$SAMP"
    COL=$(head -1 "$REF" | tr '\t' '\n' | grep -n '^DMN_pfc_med$' | cut -d: -f1)
    if [ -n "$COL" ] && [ -f "$CUR" ]; then
      if cmp -s <(cut -f"$COL" "$REF") <(cut -f"$COL" "$CUR"); then
        echo "ERROR: variant '$v' produced a DMN_pfc time series byte-identical to" >&2
        echo "       strict ($SAMP). The masks changed but the extraction did not" >&2
        echo "       use them. Aborting instead of writing a fake sensitivity row." >&2
        GUARD_FAIL=1
      else
        echo "    guard OK: DMN_pfc differs from strict ($SAMP, col $COL)"
      fi
    else
      echo "    WARNING: guard could not run (col='$COL', cur exists=$([ -f "$CUR" ] && echo yes || echo no))" >&2
    fi
  else
    echo "    WARNING: guard could not run — no reference tsv under $VAR/strict/network_ts" >&2
  fi
  set -e -o pipefail
  [ "$GUARD_FAIL" -eq 0 ] || exit 1

  echo "--- [3/4] block segmentation + correlations"
  python3 "$SCRIPTDIR/build_connectivity.py" | tail -12

  echo "--- [4/4] models"
  Rscript "$SCRIPTDIR/H4H5_models.R" | sed -n '/=== 1. CONFIRMATORY/,/Holm-adjusted/p'

  stash_variant "$v"
  echo "==> stashed -> $VAR/$v/"
done

echo
echo "################################################################"
echo "### H4 across PFC definitions (confirmatory: maint / median / collapsed)"
echo "################################################################"
for v in strict "${VARIANTS[@]}"; do
  f="$VAR/$v/H4H5_results.csv"
  [ -f "$f" ] || continue
  awk -F, -v V="$v" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; next}
    $h["analysis"]=="confirmatory" && $h["hypothesis"]=="H4" {
      printf "  %-7s b = %+.4f [%+.4f, %+.4f]  t = %+.2f  p = %.4f  dz = %+.2f\n",
             V, $h["est"], $h["ci_lo"], $h["ci_hi"], $h["t"], $h["p"], $h["dz"] }' "$f"
done
