#!/usr/bin/env bash
# =============================================================================
# h2_order_covariate.sh — does the H2 interaction depend on which mode came first?
#
# Mode order was not counterbalanced as registered: the task cycled a fixed sequence, so 45
# of 56 participants met the analytic mode first (deviation M7). Reviewers asked for order to
# be tested on the imaging, not only on the ratings. Two whole-brain tests on the registered
# H2 input (group/A/H2_DecVsAnal/cope4d, one interaction map per participant):
#
#   1. COVARIATE MODEL. design = [1, order(demeaned)], order = +1 analytic-first,
#      -1 decentered-first. Contrasts 1-2: the H2 effect adjusted for order (the intercept,
#      evaluated at the sample's mean order). Contrasts 3-4: does H2 differ by order group.
#
# SIGN. cope4d holds DECENTERED - ANALYTIC reactivity (H2_DecVsAnal), so the registered
# direction, Analytic > Decentered, is the NEGATIVE contrast (tstat2), exactly as in the
# registered map. +order (tstat3) = Dec - Anal larger in analytic-first = the registered H2
# SMALLER in analytic-first participants.
#
# SKIP_RANDOMISE=1 rebuilds only the summary from existing maps.
#   2. ANALYTIC-FIRST ONLY (n = 45). One-sample test of H2 in the participants who share one
#      order, so no between-order difference can contribute.
#
# Same settings as group_analysis.sh: TFCE, 5 000 permutations, group mask, -x --uncorrp,
# each tail as its own contrast. Order is read from the task log: the mode of the first
# block of the first run.
#
# Writes: group/A/H2_order_covariate/, group/A/H2_analytic_first/, group/h2_order_covariate.txt
# =============================================================================
set -euo pipefail
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
. "$SCRIPTDIR/config.sh"
NPERM="${NPERM:-5000}"
G="$MINDLOCK_ROOT/group/A"
SRC="$G/H2_DecVsAnal"
GMASK="$G/group_mask.nii.gz"
OUT="$MINDLOCK_ROOT/group/h2_order_covariate.txt"
C="$G/H2_order_covariate"; F="$G/H2_analytic_first"
mkdir -p "$C" "$F"
# Per-participant intermediates (order codes, design text) go to a temp dir, not group/:
# the public sync copies every group/**/*.txt, and row-level design data stays private.
T="$(mktemp -d)"; trap 'rm -rf "$T"' EXIT

# order per participant, in design.keep order
Rscript - "$SRC/design.keep" "$MINDLOCK_ROOT/repo/Data/BehavioralProcessed.csv" "$T/order.txt" <<'RS'
a <- commandArgs(TRUE)
keep <- readLines(a[1])
b <- read.csv(a[2])
b <- b[b$trial_type == "Generation", ]
b <- b[order(b$subid, b$session, b$run, b$onset), ]
first <- tapply(b$frame, b$subid, function(x) x[1])
o <- ifelse(first[keep] == "Judge", 1, -1)
if (anyNA(o)) stop("order missing for: ", paste(keep[is.na(o)], collapse = ", "))
writeLines(as.character(o), a[3])
cat(sprintf("order: %d analytic-first, %d decentered-first\n", sum(o == 1), sum(o == -1)))
RS

N=$(wc -l < "$SRC/design.keep")
# ---- 1. covariate model ------------------------------------------------------
awk '{s+=$1; v[NR]=$1} END{m=s/NR; for(i=1;i<=NR;i++) printf "1 %.6f\n", v[i]-m}' "$T/order.txt" > "$T/design_c.txt"
Text2Vest "$T/design_c.txt" "$C/design.mat"
printf '1 0\n-1 0\n0 1\n0 -1\n' > "$T/contrasts_c.txt"
Text2Vest "$T/contrasts_c.txt" "$C/design.con"
cp "$SRC/design.keep" "$C/design.keep"
if [ "${SKIP_RANDOMISE:-0}" != 1 ]; then
echo "[covariate] randomise, N=$N, $NPERM perms $(date '+%F %T')"
randomise -i "$SRC/cope4d.nii.gz" -o "$C/H2_order" -d "$C/design.mat" -t "$C/design.con" \
          -m "$GMASK" -T -n "$NPERM" -x --uncorrp > "$C/randomise.log" 2>&1
fi

# ---- 2. analytic-first subgroup ---------------------------------------------
idx=$(awk '$1==1{printf "%d,", NR-1}' "$T/order.txt" | sed 's/,$//')
fslselectvols -i "$SRC/cope4d.nii.gz" -o "$F/cope4d.nii.gz" --vols="$idx"
NF=$(fslnvols "$F/cope4d.nii.gz")
awk -v n="$NF" 'BEGIN{for(i=0;i<n;i++) print 1}' > "$T/design_f.txt"; Text2Vest "$T/design_f.txt" "$F/design.mat"
printf '1\n-1\n' > "$T/contrasts_f.txt"; Text2Vest "$T/contrasts_f.txt" "$F/design.con"
paste -d' ' "$T/order.txt" "$SRC/design.keep" | awk '$1==1{print $2}' > "$F/design.keep"
if [ "${SKIP_RANDOMISE:-0}" != 1 ]; then
echo "[analytic-first] randomise, N=$NF, $NPERM perms $(date '+%F %T')"
randomise -i "$F/cope4d.nii.gz" -o "$F/H2_afirst" -d "$F/design.mat" -t "$F/design.con" \
          -m "$GMASK" -T -n "$NPERM" -x --uncorrp > "$F/randomise.log" 2>&1
fi

# ---- summary -----------------------------------------------------------------
THR=$(corrp_thr "$NPERM")
vox() { fslstats "$1" -l "$THR" -V | awk '{print $1}'; }
dice() { fslmaths "$1" -thr "$THR" -bin /tmp/_da_$$; fslmaths "$2" -thr "$THR" -bin /tmp/_db_$$
  local a b ab; a=$(fslstats /tmp/_da_$$ -V | awk '{print $1}'); b=$(fslstats /tmp/_db_$$ -V | awk '{print $1}')
  ab=$(fslmaths /tmp/_da_$$ -mul /tmp/_db_$$ /tmp/_dab_$$ && fslstats /tmp/_dab_$$ -V | awk '{print $1}')
  rm -f /tmp/_d*_$$.nii.gz; awk -v a="$a" -v b="$b" -v ab="$ab" 'BEGIN{printf (a+b>0? "%.3f" : "n/a"), 2*ab/(a+b)}'; }
REF="$SRC/H2_DecVsAnal_tfce_corrp_tstat2.nii.gz"    # registered H2, Analytic > Decentered
{
echo "H2 and mode order — whole-brain checks"
echo "Generated by code/h2_order_covariate.sh, $(date '+%F %T'). TFCE, $NPERM permutations, pFWE < $PFWE_TAIL per tail."
echo "Order: $(awk '$1==1' "$T/order.txt" | wc -l) analytic-first, $(awk '$1==-1' "$T/order.txt" | wc -l) decentered-first (N = $N)."
echo
echo "Registered H2 (no covariate), Analytic > Decentered:      $(vox "$REF") voxels"
echo
echo "=== 1. H2 adjusted for order group ==="
echo "  Analytic > Decentered (registered dir.):  $(vox "$C/H2_order_tfce_corrp_tstat2.nii.gz") voxels   Dice with registered: $(dice "$REF" "$C/H2_order_tfce_corrp_tstat2.nii.gz")"
echo "  Decentered > Analytic:                    $(vox "$C/H2_order_tfce_corrp_tstat1.nii.gz") voxels"
echo "  H2 smaller in analytic-first (order +):   $(vox "$C/H2_order_tfce_corrp_tstat3.nii.gz") voxels   max 1-p $(fslstats "$C/H2_order_tfce_corrp_tstat3.nii.gz" -R | awk '{print $2}')"
echo "  H2 larger in analytic-first (order -):    $(vox "$C/H2_order_tfce_corrp_tstat4.nii.gz") voxels   max 1-p $(fslstats "$C/H2_order_tfce_corrp_tstat4.nii.gz" -R | awk '{print $2}')"
echo
echo "=== 2. H2 in the analytic-first participants only (n = $NF) ==="
echo "  Analytic > Decentered (registered dir.):  $(vox "$F/H2_afirst_tfce_corrp_tstat2.nii.gz") voxels   Dice with registered: $(dice "$REF" "$F/H2_afirst_tfce_corrp_tstat2.nii.gz")"
echo "  Decentered > Analytic:                    $(vox "$F/H2_afirst_tfce_corrp_tstat1.nii.gz") voxels"
fslmaths "$REF" -thr "$THR" -bin "$T/refmask"
mt() { fslstats "$1" -k "$T/refmask" -M | awk '{printf "%.3f", $1}'; }
tfull=$(mt "$SRC/H2_DecVsAnal_tstat2"); tsub=$(mt "$F/H2_afirst_tstat2")
# Uncorrected, descriptive: voxel p < .05 one-tailed inside the corrected region.
fslmaths "$F/H2_afirst_vox_p_tstat2" -thr 0.95 -bin -mas "$T/refmask" "$T/unc"
echo "  Inside the registered H2 region ($(vox "$REF") voxels):"
echo "    voxels at uncorrected p < .05 in the subgroup: $(fslstats "$T/unc" -V | awk '{print $1}')"
echo "    mean t: full sample $tfull; subgroup $tsub; full x sqrt($NF/$N) = $(awk -v t="$tfull" -v a="$NF" -v b="$N" 'BEGIN{printf "%.3f", t*sqrt(a/b)}') (the loss expected from sample size alone)"
echo "    (the region is selected on the full-sample H2, so both means are inflated; the comparison is between them)"
} > "$OUT"
cat "$OUT"
echo "##### DONE $(date '+%F %T')"
