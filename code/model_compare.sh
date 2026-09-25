#!/usr/bin/env bash
# model_compare.sh [B] [C] ...
#
# Tabulates the alternative first-level MODELS (see run_model_bc.sh) against the
# registered model, on H1 (cope1) and H2 (cope2), both tails.
#
# The question model B answers: white-matter BOLD is DELAYED relative to grey-matter
# BOLD, so a canonical-HRF-only model under-fits it. If the H1 Suicide>Neutral effect
# GROWS under B (derivatives on every task EV), that is positive evidence the signal is
# neural rather than a physiological confound. If it is unchanged or shrinks, the
# delayed-response signature is absent.
#
# cope1/cope2 keep their registered weights under B — derivatives are modelled but
# never contrasted — so the copes are directly comparable across models.
#
# Tissue tabulation is IDENTICAL to h1_tissue_nuisance.sh (Harvard-Oxford subcortical
# labels 1/12 = cerebral WM, 2/13 = cerebral cortex, nearest-neighbour into 2 mm MNI)
# so the numbers sit on the same footing as the existing diagnostics.
#
# Reads : group/A/{H1_SuiVsNeu,H2_DecVsAnal}/ and group_model<M>/A/ same
# Writes: group/model_compare.txt
set -uo pipefail
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
. "$SCRIPTDIR/config.sh"
MODELS=("$@"); [ "${#MODELS[@]}" -eq 0 ] && MODELS=(B)
NPERM="${NPERM:-5000}"
OUT="$MINDLOCK_ROOT/group/model_compare.txt"
T="${TMPDIR:-/tmp}/modelcmp.$$"
mkdir -p "$T"
trap 'rm -rf "$T"' EXIT

THR=$(awk -v n="$NPERM" 'BEGIN{printf "%.6f", 0.95 + 0.5/n}')
STD="$FSLDIR/data/standard/MNI152_T1_2mm_brain"
SUB="$FSLDIR/data/atlases/HarvardOxford/HarvardOxford-sub-maxprob-thr25-2mm.nii.gz"
fslmaths "$SUB" -thr 1 -uthr 1 -bin "$T/a"; fslmaths "$SUB" -thr 12 -uthr 12 -bin "$T/b"
fslmaths "$T/a" -add "$T/b" -bin "$T/WMa"
fslmaths "$SUB" -thr 2 -uthr 2 -bin "$T/a"; fslmaths "$SUB" -thr 13 -uthr 13 -bin "$T/b"
fslmaths "$T/a" -add "$T/b" -bin "$T/CTXa"

# row <corrp_map> <tstat_map> <label>
row () {
  local n w c t2 pk
  if [ ! -f "$1" ]; then printf "  %-34s %s\n" "$3" "(absent)"; return; fi
  fslmaths "$1" -thr "$THR" -bin "$T/s"
  n=$(fslstats "$T/s" -V | awk '{print $1}')
  # peak t inside the corrected cluster; -R max over the whole map if nothing survives
  if [ "$n" -eq 0 ]; then
    pk=$(fslstats "$2" -R | awk '{printf "%.2f", $2}')
    printf "  %-34s %7d vox   %-28s peak t %s (uncorr)\n" "$3" 0 "" "$pk"; return
  fi
  pk=$(fslstats "$2" -k "$T/s" -R | awk '{printf "%.2f", $2}')
  flirt -in "$T/s" -ref "$STD" -applyxfm -usesqform -interp nearestneighbour -out "$T/s2" 2>/dev/null
  fslmaths "$T/s2" -thr 0.5 -bin "$T/s2"
  t2=$(fslstats "$T/s2" -V | awk '{print $1}')
  w=$(fslmaths "$T/s2" -mas "$T/WMa" "$T/x" && fslstats "$T/x" -V | awk '{print $1}')
  c=$(fslmaths "$T/s2" -mas "$T/CTXa" "$T/x" && fslstats "$T/x" -V | awk '{print $1}')
  awk -v l="$3" -v n="$n" -v t="$t2" -v w="$w" -v c="$c" -v p="$pk" \
    'BEGIN{printf "  %-34s %7d vox   WM %5.1f%%  cortex %5.1f%%   peak t %s\n", l, n, 100*w/t, 100*c/t, p}'
}

# block <group_dir> <heading>
block () {
  local G="$1"
  echo "$2"
  if [ ! -d "$G" ]; then echo "  (group dir $G absent — not run yet)"; echo; return; fi
  # run_model_bc.sh writes design.keep at the VARIANT level; group_analysis.sh writes one
  # per test instead, so the registered model has no $G/design.keep and reported "N = ?".
  # Fall back to the H1 test's keep file, which is the same sample.
  local nsub="?"
  if   [ -f "$G/design.keep" ];               then nsub=$(wc -l < "$G/design.keep")
  elif [ -f "$G/H1_SuiVsNeu/design.keep" ];   then nsub=$(wc -l < "$G/H1_SuiVsNeu/design.keep")
  fi
  local nv="?"
  [ -f "$G/group_mask.nii.gz" ] && nv=$(fslstats "$G/group_mask.nii.gz" -V | awk '{print $1}')
  echo "  N = $nsub, mask = $nv voxels"
  row "$G/H1_SuiVsNeu/H1_SuiVsNeu_tfce_corrp_tstat1.nii.gz" \
      "$G/H1_SuiVsNeu/H1_SuiVsNeu_tstat1.nii.gz"  "H1  Suicide > Neutral"
  row "$G/H1_SuiVsNeu/H1_SuiVsNeu_tfce_corrp_tstat2.nii.gz" \
      "$G/H1_SuiVsNeu/H1_SuiVsNeu_tstat2.nii.gz"  "H1  Neutral > Suicide"
  row "$G/H2_DecVsAnal/H2_DecVsAnal_tfce_corrp_tstat1.nii.gz" \
      "$G/H2_DecVsAnal/H2_DecVsAnal_tstat1.nii.gz" "H2  Dec > Anal reactivity"
  row "$G/H2_DecVsAnal/H2_DecVsAnal_tfce_corrp_tstat2.nii.gz" \
      "$G/H2_DecVsAnal/H2_DecVsAnal_tstat2.nii.gz" "H2  Anal > Dec reactivity"
  echo
}

{
  echo "First-level model comparison — variant A, corrp > $THR (TFCE, $NPERM perms)"
  echo "Analysis-mask base rate: WM 31.0%, cortex 54.9%."
  echo "Peak t is the max of the t map inside the corrected cluster."
  echo
  block "$MINDLOCK_ROOT/group/A" "REGISTERED (canonical HRF, 20 confounds) — the confirmatory model"
  for M in "${MODELS[@]}"; do
    case "$M" in
      B) H="MODEL B (+ temporal derivatives on task EVs) — is the response DELAYED?" ;;
      C) H="MODEL C (+ white_matter regressor, 21 confounds) — how much of H1 needs WM signal?" ;;
      *) H="MODEL $M" ;;
    esac
    block "$MINDLOCK_ROOT/group_model$M/A" "$H"
  done
} | tee "$OUT"
echo "== MODEL COMPARE DONE -> $OUT"
