#!/usr/bin/env bash
# Central config for the MindLock FSL pipeline on native Linux.
# Set MINDLOCK_ROOT to the directory that contains: fmriprep/  FSL/  fsl_results/  code/
# Every pipeline script sources this file.
MINDLOCK_ROOT="${MINDLOCK_ROOT:-/media/normega/BigStore/Mindlock}"

FP="$MINDLOCK_ROOT/fmriprep"
EVROOT="$MINDLOCK_ROOT/FSL/evs"
# CONFROOT and RESROOT_BASE are env-overridable so alternative first-level MODELS
# (see code/run_model_bc.sh) can be built without touching the registered pipeline.
# Unset, they resolve exactly as before.
CONFROOT="${CONFROOT:-$MINDLOCK_ROOT/FSL/confounds}"
CODE="$MINDLOCK_ROOT/code"
GEN="$CODE/make_firstlevel_fsf.py"
RESROOT_BASE="${RESROOT_BASE:-$MINDLOCK_ROOT/fsl_results}"
# Extra flags passed through to make_firstlevel_fsf.py (e.g. --deriv for model B).
FSF_EXTRA="${FSF_EXTRA:-}"
WORKROOT="${WORKROOT:-$MINDLOCK_ROOT/featwork}"   # override to a fast NVMe scratch for parallel throughput
LOGDIR="$MINDLOCK_ROOT/FSL/logs"

FSLDIR="${FSLDIR:-$HOME/fsl}"
export FSLDIR
[ -f "$FSLDIR/etc/fslconf/fsl.sh" ] && . "$FSLDIR/etc/fslconf/fsl.sh"
export PATH="$FSLDIR/share/fsl/bin:$PATH"

# Whole-brain inference threshold on the randomise corrp (1 - p) maps. PFWE_TAIL is the
# familywise alpha PER TAIL: each direction is a separate contrast with its own FWE
# correction, so .025 per tail is a two-sided .05 (decided 2026-10-29; until then .05
# per tail was used). The sensitivity levels .05 and .005 per tail are tabulated by
# code/threshold_sensitivity.sh. R scripts read the same value via code/corrp_threshold.R.
#
# corrp is quantised at 1/NPERM and `fslmaths -thr` is inclusive, so the cut sits half a
# step above 1 - PFWE_TAIL: it excludes voxels at exactly p = PFWE_TAIL and keeps the
# next level up. Pass NPERM if a script uses a non-default permutation count.
PFWE_TAIL="${PFWE_TAIL:-0.025}"
export PFWE_TAIL
corrp_thr(){ awk -v p="${2:-$PFWE_TAIL}" -v n="${1:-${NPERM:-5000}}" 'BEGIN{printf "%.6f", 1 - p + 0.5/n}'; }
