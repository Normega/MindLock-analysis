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
