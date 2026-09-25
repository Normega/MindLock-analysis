#!/usr/bin/env bash
# verify_and_fe.sh — wait for the first-level batch to finish, verify the outputs
# are complete and readable, and only then start within-subject fixed effects.
#
#   nohup bash code/verify_and_fe.sh > FSL/logs/verify_and_fe.log 2>&1 &
#
# Refuses to start FE on an incomplete or corrupt first level: the group stage
# reads whatever FE produces without re-checking, so a missing run would silently
# become a subject averaged over fewer runs than intended.
set -uo pipefail
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
. "$SCRIPTDIR/config.sh"

BATCHLOG="${BATCHLOG:-$LOGDIR/rerun20_resume3.log}"
NPROC="${NPROC:-10}"
say() { echo "$(date '+%F %T')  $*"; }

## ---- 1. wait for the batch -------------------------------------------------
say "waiting for the first-level batch to finish"
while pgrep -f 'xargs -P[0-9]+ -L1 bash .*feat_one_run.sh' >/dev/null 2>&1 ||
      pgrep -f 'batch_firstlevel.sh' >/dev/null 2>&1; do sleep 60; done
sleep 20   # let the last mv/echo land
say "batch process has exited"

FAILED=0
bad() { echo "  ✗ $*"; FAILED=1; }
ok()  { echo "  ✓ $*"; }

## ---- 2. the batch's own tally ----------------------------------------------
say "checking the batch log: $BATCHLOG"
for s in FAIL EXCL NOBOLD NOCONF NOEV; do
  n=$(grep -c "^$s" "$BATCHLOG" || true)
  [ "$n" -eq 0 ] && ok "no $s lines" || bad "$n $s line(s) — investigate before FE"
done
NOK=$(grep -c '^OK' "$BATCHLOG" || true); NSKIP=$(grep -c '^SKIP' "$BATCHLOG" || true)
NJOBS=$(grep -m1 'Launching' "$BATCHLOG" | grep -oP '\d+(?= jobs)')
TALLY=$((NOK + NSKIP))
[ "$TALLY" -eq "$NJOBS" ] && ok "all $NJOBS jobs accounted for ($NOK OK, $NSKIP skip)" \
  || bad "only $TALLY of $NJOBS jobs accounted for"

## ---- 3. every expected run-level output exists, with the right cope count ---
# Expected jobs are recomputed from the fMRIPrep tree the same way
# batch_firstlevel.sh builds them, not read back from the log — so a job the log
# never mentions is still caught.
say "checking every expected .feat"
declare -A NCOPE=( [A]=13 [B]=11 )
MISS=0; WRONGN=0; NODOF=0; TOTAL=0
for SUB in $(find "$FP" -maxdepth 1 -type d -name 'sub-*' -printf '%f\n' | sort); do
  while IFS= read -r BOLD; do
    [ -z "$BOLD" ] && continue
    rr=$(basename "$BOLD" | sed -E 's/.*_run-([0-9]+)_space.*/\1/'); RUN="run-$((10#$rr))"
    for V in A B; do
      TOTAL=$((TOTAL+1))
      F="$RESROOT_BASE/$V/$SUB/${SUB}_${RUN}.feat"
      if [ ! -f "$F/stats/cope1.nii.gz" ]; then
        echo "    MISSING $V $SUB $RUN"; MISS=$((MISS+1)); continue
      fi
      n=$(ls "$F"/stats/cope*.nii.gz 2>/dev/null | wc -l)
      [ "$n" -eq "${NCOPE[$V]}" ] || { echo "    COPES $V $SUB $RUN: $n (expected ${NCOPE[$V]})"; WRONGN=$((WRONGN+1)); }
      [ -s "$F/stats/dof" ] || { echo "    NO DOF $V $SUB $RUN"; NODOF=$((NODOF+1)); }
    done
  done < <(find "$FP/$SUB" -name \
      "${SUB}_ses-1_task-IMAGEN_run-*_space-MNI152NLin2009cAsym_desc-preproc_bold.nii.gz" 2>/dev/null | sort)
done
[ "$MISS"   -eq 0 ] && ok "all $TOTAL expected .feat present" || bad "$MISS of $TOTAL missing"
[ "$WRONGN" -eq 0 ] && ok "cope counts correct (A=13, B=11)"  || bad "$WRONGN with wrong cope count"
[ "$NODOF"  -eq 0 ] && ok "stats/dof present everywhere"      || bad "$NODOF missing stats/dof (FE needs it)"

## ---- 4. the files actually decompress --------------------------------------
# Same failure mode as sub-011 run-4: full-size file, mangled bytes, reads as
# blanks. Only the volumes FE consumes are swept, to keep this to a few minutes.
say "gzip-testing every cope/varcope/mask FE will read"
BAD=$(find "$RESROOT_BASE" -regextype posix-extended \
        -regex '.*/(cope|varcope)[0-9]+\.nii\.gz|.*/mask\.nii\.gz' -print0 \
      | xargs -0 -P"$NPROC" -I{} bash -c 'gzip -t "$1" 2>/dev/null || echo "CORRUPT $1"' _ {})
NCHK=$(find "$RESROOT_BASE" -regextype posix-extended \
        -regex '.*/(cope|varcope)[0-9]+\.nii\.gz|.*/mask\.nii\.gz' | wc -l)
if [ -n "$BAD" ]; then echo "$BAD"; bad "$(printf '%s\n' "$BAD" | grep -c CORRUPT) of $NCHK corrupt"
else ok "all $NCHK files decompress cleanly"; fi

## ---- 5. room to write ------------------------------------------------------
AVAIL=$(df -BG --output=avail "$RESROOT_BASE" | tail -1 | tr -dc '0-9')
[ "$AVAIL" -ge 20 ] && ok "${AVAIL}G free" || bad "only ${AVAIL}G free"

## ---- 6. go / no-go ---------------------------------------------------------
if [ "$FAILED" -ne 0 ]; then
  say "VERIFICATION FAILED — not starting fixed effects"; exit 1
fi
say "verification passed; starting within-subject fixed effects (NPROC=$NPROC)"
# batch_fe.sh appends to fe_summary.log, so tally only the lines this run adds —
# grepping the whole file sums every past session and overstates the count.
SUMMARY="$LOGDIR/fe_summary.log"
PRELINES=$([ -f "$SUMMARY" ] && wc -l < "$SUMMARY" || echo 0)
NPROC="$NPROC" bash "$SCRIPTDIR/batch_fe.sh"
say "fixed effects finished"
tail -n +$((PRELINES + 1)) "$SUMMARY" | grep -Eho '^(OK|SKIP|FAIL|NORUNS)' | sort | uniq -c
