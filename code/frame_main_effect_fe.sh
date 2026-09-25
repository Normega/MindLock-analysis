#!/usr/bin/env bash
# frame_main_effect_fe.sh <A|B>
#
# The Decentered-vs-Analytic MAIN EFFECT, estimated PROPERLY — precision-weighted fixed
# effects across runs, exactly as every other contrast in this pipeline — without refitting
# the first level. Supersedes frame_main_effect.sh, which was an unweighted screen costing
# ~15% of t and biased toward the null.
#
# WHY THE CONTRAST IS MISSING. None of the 13 first-level contrasts is a frame main effect.
# The imaging tests the content main effect (cope1 -> H1), the interaction (cope2 -> H2), the
# two simple effects and the four cells, but never "does Decentered differ from Analytic
# overall". That is the one question the rest of the study answers at every OTHER level:
# H4 (coupling), the LEiDA visual substate, and both behavioural measures are all frame main
# effects. Activation was the only level with no frame test.
#
# THE OBSTACLE, AND HOW IT IS SOLVED. Fixed effects is precision-weighted per contrast, so the
# frame contrast cannot be built from the fixed-effects CELL estimates — FE(a-b) != FE(a)-FE(b),
# checked and off by up to 229 units on a map ranging ~1200. Proper FE needs a per-run cope AND
# varcope for the new contrast. The cope is exact at run level (a linear combination of c'beta
# from one fit). The varcope was believed unrecoverable, because the required off-diagonal
# covariance terms are underdetermined by the 13 estimated varcopes.
#
# They are recoverable a different way. For any contrast, var = c'(X'X)^-1 c * sigma^2, so the
# RATIO of two contrasts' variances is a pure design quantity. FILM's prewhitening makes
# (X'X)^-1 voxel-dependent, but it affects both contrasts almost identically, so the ratio
# survives. Validated by predicting varcope2 from varcope1 on the design ratio and comparing
# with the real varcope2:
#
#     spatial correlation r = 0.999934
#     median predicted/actual = 0.9855
#     90% of voxels within [0.970, 0.998]
#
# A ~1.5% systematic scale error is immaterial here: FLAMEO uses varcopes only to WEIGHT runs
# relative to one another, and randomise's one-sample group test uses the copes alone.
#
#   frame = (Maint_Sense_N + Maint_Sense_S - Maint_Judge_N - Maint_Judge_S) / 2
#         = (cope5 + cope6 - cope7 - cope8) / 2          exact, at RUN level
#   varcope_frame = varcope1 * [c_frame'(X'X)^-1 c_frame] / [c_1'(X'X)^-1 c_1]   per run
#
# Sign follows cope2's convention, so tstat1 = Decentered > Analytic in both.
#
# Unregistered and exploratory. Reads fsl_results/<V>/, writes group/<V>/Frame_DecVsAnal/.
set -uo pipefail
V="${1:-A}"
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
. "$SCRIPTDIR/config.sh"
NPERM="${NPERM:-5000}"
RES="$MINDLOCK_ROOT/fsl_results/$V"
GROUP="$MINDLOCK_ROOT/group/$V"
TEST="Frame_DecVsAnal"
d="$GROUP/$TEST"; mkdir -p "$d"
W="${TMPDIR:-/tmp}/framefe_$V"; mkdir -p "$W"

if [ -f "$d/${TEST}_tfce_corrp_tstat2.nii.gz" ]; then
  echo "[$TEST] SKIP (already two-tailed) — move $d aside to re-run"; exit 0
fi

subs=()
for sd in "$RES"/sub-*; do
  s=$(basename "$sd")
  mapfile -t runs < <(find "$sd" -maxdepth 1 -name "${s}_run-*.feat" -type d | sort)
  keep=()
  for r in "${runs[@]}"; do
    ok=1; for c in 1 5 6 7 8; do [ -f "$r/stats/cope$c.nii.gz" ] || ok=0; done
    [ -f "$r/stats/varcope1.nii.gz" ] && [ -f "$r/design.mat" ] || ok=0
    [ "$ok" = 1 ] && keep+=("$r")
  done
  [ "${#keep[@]}" -lt 2 ] && continue

  fe="$W/$s"; mkdir -p "$fe"
  MASK="$fe/mask.nii.gz"; cp "${keep[0]}/mask.nii.gz" "$MASK"
  for ((i=1;i<${#keep[@]};i++)); do fslmaths "$MASK" -mul "${keep[$i]}/mask.nii.gz" "$MASK"; done
  fslmaths "$MASK" -bin "$MASK"

  cps=(); vcs=(); dfs=()
  for r in "${keep[@]}"; do
    b=$(basename "$r")
    # exact cope for the frame contrast
    fslmaths "$r/stats/cope5.nii.gz" -add "$r/stats/cope6.nii.gz" \
             -sub "$r/stats/cope7.nii.gz" -sub "$r/stats/cope8.nii.gz" -div 2 "$fe/c_$b"
    # design-derived variance ratio for THIS run, then scale varcope1
    ratio=$(Rscript --vanilla -e '
      a <- commandArgs(TRUE); ln <- readLines(a[1])
      X <- as.matrix(read.table(text = ln[(grep("^/Matrix", ln)+1):length(ln)]))
      Xi <- solve(crossprod(X)); k <- ncol(X)
      cv <- function(w){ c <- numeric(k); c[5:8] <- w; as.numeric(t(c) %*% Xi %*% c) }
      cat(sprintf("%.10f", cv(c(1,1,-1,-1)/2) / cv(c(-1,1,-1,1))))' "$r/design.mat" 2>/dev/null)
    [ -z "$ratio" ] && { echo "  ratio failed for $b" >&2; continue; }
    fslmaths "$r/stats/varcope1.nii.gz" -mul "$ratio" "$fe/v_$b"
    dof=$(tr -d '[:space:]' < "$r/stats/dof" 2>/dev/null); dof=${dof:-1}
    fslmaths "$MASK" -mul "$dof" "$fe/d_$b"
    cps+=("$fe/c_$b"); vcs+=("$fe/v_$b"); dfs+=("$fe/d_$b")
  done
  [ "${#cps[@]}" -lt 2 ] && continue

  fslmerge -t "$fe/c4d" "${cps[@]}"; fslmerge -t "$fe/v4d" "${vcs[@]}"; fslmerge -t "$fe/d4d" "${dfs[@]}"
  n=${#cps[@]}
  { echo "/NumWaves 1"; echo "/NumPoints $n"; echo "/Matrix"; for ((i=0;i<n;i++)); do echo 1; done; } > "$fe/design.mat"
  { echo "/ContrastName1 mean"; echo "/NumWaves 1"; echo "/NumContrasts 1"; echo "/Matrix"; echo 1; } > "$fe/design.con"
  { echo "/NumWaves 1"; echo "/NumPoints $n"; echo "/Matrix"; for ((i=0;i<n;i++)); do echo 1; done; } > "$fe/design.grp"
  rm -rf "$fe/out"
  flameo --cope="$fe/c4d" --vc="$fe/v4d" --dvc="$fe/d4d" --mask="$MASK" \
         --ld="$fe/out" --dm="$fe/design.mat" --tc="$fe/design.con" --cs="$fe/design.grp" \
         --runmode=fe > "$fe/flameo.log" 2>&1
  [ -f "$fe/out/cope1.nii.gz" ] && subs+=("$s") || echo "  flameo failed for $s" >&2
done

echo "== $TEST: ${#subs[@]} subjects with a fixed-effects frame estimate"
[ "${#subs[@]}" -lt 40 ] && { echo "too few subjects" >&2; exit 1; }

files=(); for s in "${subs[@]}"; do files+=("$W/$s/out/cope1.nii.gz"); done
fslmerge -t "$d/cope4d.nii.gz" "${files[@]}"
printf '%s\n' "${subs[@]}" > "$d/design.keep"
python3 "$SCRIPTDIR/build_group_design.py" --mode onesample --subjects "${subs[@]}" --out "$d/design" >/dev/null

GMASK="$GROUP/group_mask.nii.gz"
echo "   $(date '+%F %T') randomise one-sample, N=${#subs[@]}, $NPERM perms"
randomise -i "$d/cope4d.nii.gz" -o "$d/$TEST" -d "$d/design.mat" -t "$d/design.con" \
          -m "$GMASK" -T -n "$NPERM" -x --uncorrp

THR=$(awk -v n="$NPERM" 'BEGIN{printf "%.6f", 0.95 + 0.5/n}')
echo "== $TEST DONE $(date '+%F %T')"
for t in 1 2; do
  f="$d/${TEST}_tfce_corrp_tstat${t}.nii.gz"; [ -f "$f" ] || continue
  n=$(fslmaths "$f" -thr "$THR" -bin "$W/s" && fslstats "$W/s" -V | awk '{print $1}')
  lab=$([ "$t" = 1 ] && echo "Decentered > Analytic" || echo "Analytic > Decentered")
  printf "   tstat%s  %-24s %7s voxels\n" "$t" "$lab" "$n"
done
