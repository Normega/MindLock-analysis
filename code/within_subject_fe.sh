#!/usr/bin/env bash
# within_subject_fe.sh <sub-XXX> <A|B>
# Combine a subject's completed run-level FEAT copes into ONE per-contrast
# fixed-effects estimate (variance-weighted across runs), via flameo.
#
# fMRIPrep data are already in a common MNI152NLin2009cAsym grid (verified
# identical sform across all runs/subjects), so NO registration/resampling is
# needed — we feed the run-level cope/varcope straight into flameo fixed-effects.
#
# Output: $RESROOT_BASE/<variant>/<sub>/fe/cope<c>.feat/stats/{cope1,varcope1,tstat1,zstat1}
# The cope1 of each is the subject-level estimate fed to the group stage.
set -uo pipefail
SUB="$1"; VARIANT="$2"
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
. "$SCRIPTDIR/config.sh"

SUBDIR="$RESROOT_BASE/$VARIANT/$SUB"
FEROOT="$SUBDIR/fe"
mkdir -p "$FEROOT"

# collect completed run feats (must have stats/cope1)
mapfile -t FEATS < <(find "$SUBDIR" -maxdepth 1 -name "${SUB}_run-*.feat" -type d 2>/dev/null | sort)
RUNS=()
for f in "${FEATS[@]}"; do [ -f "$f/stats/cope1.nii.gz" ] && RUNS+=("$f"); done
NR=${#RUNS[@]}
[ "$NR" -eq 0 ] && { echo "NORUNS $VARIANT $SUB"; exit 0; }

# number of copes = count cope files in first run
NC=$(ls "${RUNS[0]}"/stats/cope*.nii.gz 2>/dev/null | wc -l)

# build a shared mask = intersection of all run masks (voxels valid in every run)
MASK="$FEROOT/mask.nii.gz"
cp "${RUNS[0]}/mask.nii.gz" "$MASK"
for ((i=1;i<NR;i++)); do fslmaths "$MASK" -mul "${RUNS[$i]}/mask.nii.gz" "$MASK"; done
fslmaths "$MASK" -bin "$MASK"

# fixed-effects design (N runs, single group mean): design.mat/con/grp + dof volumes
DES="$FEROOT/design"
{ echo "/NumWaves 1"; echo "/NumPoints $NR"; echo "/Matrix"; for ((i=0;i<NR;i++)); do echo 1; done; } > "$DES.mat"
{ echo "/ContrastName1 mean"; echo "/NumWaves 1"; echo "/NumContrasts 1"; echo "/Matrix"; echo 1; } > "$DES.con"
{ echo "/NumWaves 1"; echo "/NumPoints $NR"; echo "/Matrix"; for ((i=0;i<NR;i++)); do echo 1; done; } > "$DES.grp"

for ((c=1;c<=NC;c++)); do
  OUT="$FEROOT/cope${c}.feat"
  [ -f "$OUT/stats/cope1.nii.gz" ] && { echo "SKIP  fe $VARIANT $SUB cope$c"; continue; }
  copes=(); vcs=(); dofs=()
  for f in "${RUNS[@]}"; do
    copes+=("$f/stats/cope${c}.nii.gz"); vcs+=("$f/stats/varcope${c}.nii.gz")
    # per-run dof volume = mask * scalar dof  (FILM writes stats/dof)
    d=$(cat "$f/stats/dof" 2>/dev/null | tr -d '[:space:]'); d=${d:-1}
    dv="$FEROOT/.dof_$(basename "$f")_c${c}.nii.gz"
    fslmaths "$MASK" -mul "$d" "$dv"; dofs+=("$dv")
  done
  C4="$FEROOT/.cope4d_c${c}.nii.gz"; V4="$FEROOT/.vc4d_c${c}.nii.gz"; D4="$FEROOT/.dof4d_c${c}.nii.gz"
  if [ "$NR" -eq 1 ]; then
    cp "${copes[0]}" "$C4"; cp "${vcs[0]}" "$V4"; cp "${dofs[0]}" "$D4"
  else
    fslmerge -t "$C4" "${copes[@]}"; fslmerge -t "$V4" "${vcs[@]}"; fslmerge -t "$D4" "${dofs[@]}"
  fi
  rm -rf "$OUT"
  # flameo writes outputs (cope1,varcope1,zstat1,...) DIRECTLY into <ld> (no stats/ subdir),
  # and creates <ld> in CWD; run from FEROOT so cope${c}.feat lands there. Inputs are absolute.
  ( cd "$FEROOT" && flameo --cope="$C4" --vc="$V4" --dvc="$D4" --mask="$MASK" \
         --ld="cope${c}.feat" --dm="$DES.mat" --cs="$DES.grp" --tc="$DES.con" \
         --runmode=fe >/dev/null 2>&1 )
  if [ -f "$OUT/cope1.nii.gz" ]; then
    rm -f "$OUT/res4d.nii.gz" "$OUT/pe1.nii.gz"   # trim: keep cope1/varcope1/tdof_t1/zstat1/tstat1
    echo "OK    fe $VARIANT $SUB cope$c ($NR runs)"
  else
    echo "FAIL  fe $VARIANT $SUB cope$c"
  fi
  rm -f "$C4" "$V4" "$D4" "${dofs[@]}"
done
