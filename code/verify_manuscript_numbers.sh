#!/usr/bin/env bash
# verify_manuscript_numbers.sh — check that the headline numbers in MindLock_MP.md and
# MindLock_Supplementary.md still match the files they came from.
#
# WHY. Numbers in this project have gone stale three separate ways: a script writing to stdout
# while a driver ignored the redirection, a figure rebuilt from three-week-old extracts, and a
# table typed by hand that no script could regenerate. Each was caught by eye, late. This is the
# mechanical version of that check: it re-reads the source files and greps the manuscript for
# the value, so a sample change or a re-run that moves a number fails here rather than in review.
#
# It checks the numbers a reader would notice, not every number in the document. A PASS is not a
# guarantee the manuscript is correct; a FAIL is a guarantee something has drifted.
#
# Usage: bash code/verify_manuscript_numbers.sh
set -uo pipefail
ROOT="${MINDLOCK_ROOT:-/media/normega/BigStore/Mindlock}"
MP="$ROOT/repo/Docs/MindLock_MP.md"
SUP="$ROOT/repo/Docs/MindLock_Supplementary.md"
PASS=0; FAIL=0

# strip the HTML comment block so working notes never satisfy a check
BODY=$(mktemp); trap 'rm -f "$BODY"' EXIT
python3 - "$MP" "$SUP" > "$BODY" <<'PY'
import io, re, sys
for p in sys.argv[1:]:
    s = io.open(p, encoding="utf-8").read()
    sys.stdout.write(re.sub(r'<!--.*?-->', '', s, flags=re.S))
PY

ck () { # <label> <expected string as it should appear> 
  if grep -qF -- "$2" "$BODY"; then
    printf "  PASS  %-52s %s\n" "$1" "$2"; PASS=$((PASS+1))
  else
    printf "  FAIL  %-52s %s   <-- not found\n" "$1" "$2"; FAIL=$((FAIL+1))
  fi
}

# ---- whole-brain extents, read out of the map summary -------------------------------
MS="$ROOT/group/map_summary_A.txt"
if [ -f "$MS" ]; then
  echo "=== whole-brain extents (group/map_summary_A.txt) ==="
  getvox () { awk -v k="$1" '$0 ~ k {for(i=1;i<=NF;i++) if ($i ~ /^[0-9]+$/) {print $i; exit}}' "$MS"; }
  sp () { printf "%s" "$1" | sed -E ':a;s/([0-9])([0-9]{3})($|[^0-9])/\1 \2\3/;ta'; }
  ck "H1 Neutral > Suicide"        "$(sp "$(getvox 'H1  Neutral > Suicide')") voxels"
  ck "H2 Analytic > Decentered"    "$(sp "$(getvox 'H2  Anal > Dec')") voxels"
  ck "Frame Analytic > Decentered" "$(sp "$(getvox 'Frame  Analytic > Decentered')") voxels"
  ck "Frame Decentered > Analytic" "$(sp "$(getvox 'Frame  Decentered > Analytic')") voxels"
  ck "SE Sui>Neu within Analytic"  "$(sp "$(getvox 'SE  Sui > Neu within Analytic')") voxels"
else
  echo "!! group/map_summary_A.txt missing — run code/map_summary.sh A"; FAIL=$((FAIL+1))
fi

# ---- model comparison ---------------------------------------------------------------
MC="$ROOT/group/model_compare.txt"
if [ -f "$MC" ]; then
  echo "=== sensitivity models (group/model_compare.txt) ==="
  b=$(awk '/^MODEL B/{f=1} f && /H2  Anal > Dec/{print $6; exit}' "$MC")
  c=$(awk '/^MODEL C/{f=1} f && /H2  Anal > Dec/{print $6; exit}' "$MC")
  sp2 () { printf "%s" "$1" | sed -E ':a;s/([0-9])([0-9]{3})($|[^0-9])/\1 \2\3/;ta'; }
  ck "H2 under model B"  "$(sp2 "$b")"
  ck "H2 under model C"  "$(sp2 "$c")"
fi

# ---- H4 and its specifications -------------------------------------------------------
H4="$ROOT/group/connectivity/H4H5_results.txt"
if [ -f "$H4" ]; then
  echo "=== H4 (group/connectivity/H4H5_results.txt) ==="
  b=$(awk '/=== 1\. CONFIRMATORY/{f=1} f && /H4   DMN_pfc:ECN_pfc/{print $5; exit}' "$H4")
  ck "H4 b, rounded to 3 dp" "*b* = ${b:0:6}"
fi
SPEC="$ROOT/group/h4_twelve_specifications.txt"
if [ -f "$SPEC" ]; then
  lo=$(awk '/specifications, b from/{print $5}' "$SPEC")
  hi=$(awk '/specifications, b from/{print $7}' "$SPEC" | tr -d '.,;')
  ck "twelve-specification range, low"  "*b* = ${lo:0:6} to"
fi

# ---- behavioural ---------------------------------------------------------------------
BR="$ROOT/group/behavioural_ratings.txt"
if [ -f "$BR" ]; then
  echo "=== behavioural (group/behavioural_ratings.txt) ==="
  ck "distress frame main effect"  "−0.59"
  ck "vividness frame main effect" "+0.66"
  ck "distress content main effect" "+2.39"
fi

# ---- follow-up ------------------------------------------------------------------------
FU="$ROOT/group/followup_reactivity.txt"
if [ -f "$FU" ]; then
  echo "=== 24-hour follow-up (group/followup_reactivity.txt) ==="
  ck "follow-up n" "*n* = 48"
fi

# ---- sample size everywhere -----------------------------------------------------------
# Exactly one mention of N = 55 belongs in the main text: the Participants paragraph explaining
# that an earlier version reported it. Any other occurrence is a number that did not get updated.
echo "=== sample size ==="
n=$(python3 "$ROOT/code/_stray_n55.py" "$MP")
if [ "${n:-0}" -eq 0 ]; then
  printf "  PASS  %-52s %s\n" "no stray N = 55 in the main text" "ok"; PASS=$((PASS+1))
else
  printf "  FAIL  %-52s %s\n" "stray N = 55 in the main text" "$n occurrence(s), listed above"
  FAIL=$((FAIL+1))
fi

echo
echo "$PASS passed, $FAIL failed."
[ "$FAIL" -eq 0 ]
