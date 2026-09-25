#!/usr/bin/env Rscript
# =============================================================================
# make_rest_confounds.R — 20-column confound files for the RESTING-STATE runs
#
# E2 (OSF xctf6, p. 8) needs resting-state network connectivity. The task-run
# confound files were built by C4_Create_FSL_EVs.R; this does the same job for
# task-rest, using the IDENTICAL regressors and the identical NA handling, so
# rest and task denoising are comparable.
#
# Writes FSL/confounds_rest/<sub>/<sub>_run-1_confounds.txt (20 cols, no header).
# The "run-1" naming matches what extract_network_ts.py expects, so the rest pass
# needs only --confdir/--outdir, not a new filename convention.
#
# Usage:  Rscript code/make_rest_confounds.R
# =============================================================================

suppressPackageStartupMessages({ library(data.table) })

ROOT <- Sys.getenv("MINDLOCK_ROOT", unset = "/media/normega/BigStore/Mindlock")
OUT  <- file.path(ROOT, "FSL", "confounds_rest")

# Identical to C4_Create_FSL_EVs.R — keep these two lists in step. If you edit
# one, edit the other, or task and rest denoising stop being comparable and the
# "same confounds as the GLM" claim in the Methods becomes false.
#
# CORRECTED 2026-07-28: rot_z and rot_z_derivative1 were absent here and in C4,
# so only 5 of the 6 rigid-body parameters were regressed out. Any connectivity
# results produced before this date used the 18-term version and must be
# regenerated alongside the task GLM.
confounds <- c(
  "trans_x", "trans_x_derivative1",
  "trans_y", "trans_y_derivative1",
  "trans_z", "trans_z_derivative1",
  "rot_x",   "rot_x_derivative1",
  "rot_y",   "rot_y_derivative1",
  "rot_z",   "rot_z_derivative1",
  "csf",     "framewise_displacement",
  "a_comp_cor_00", "a_comp_cor_01", "a_comp_cor_02",
  "a_comp_cor_03", "a_comp_cor_04", "a_comp_cor_05"
)

tsvs <- Sys.glob(file.path(ROOT, "fmriprep", "*", "ses-*", "func",
                           "*task-rest*desc-confounds_timeseries.tsv"))
cat(sprintf("found %d rest confound tsvs\n", length(tsvs)))

ok <- 0; skipped <- character()
for (f in tsvs) {
  sub <- sub("_.*$", "", basename(f))
  bold <- Sys.glob(file.path(dirname(f),
            sprintf("%s*task-rest*space-MNI152NLin2009cAsym_desc-preproc_bold.nii.gz", sub)))
  # skip subjects whose rest BOLD is missing or corrupt — E2 runs complete-case
  if (length(bold) == 0) { skipped <- c(skipped, paste(sub, "no bold")); next }
  if (system2("gzip", c("-t", shQuote(bold[1])), stdout = NULL, stderr = NULL) != 0) {
    skipped <- c(skipped, paste(sub, "corrupt bold")); next
  }

  # sub-011's rest confounds tsv is itself corrupt (unreadable) even though its
  # MNI-space BOLD passes gzip -t — so it cannot be denoised and drops out here.
  ct <- tryCatch(fread(f, na.strings = c("n/a", "NA", "")),
                 error = function(e) NULL)
  if (is.null(ct) || nrow(ct) == 0) { skipped <- c(skipped, paste(sub, "unreadable confounds tsv")); next }
  miss <- setdiff(confounds, names(ct))
  if (length(miss)) { skipped <- c(skipped, paste(sub, "missing", paste(miss, collapse = ","))); next }

  cm <- ct[, ..confounds]
  cm[, (confounds) := lapply(.SD, as.numeric), .SDcols = confounds]
  # replace NaN/NA (t=1 derivatives, first FD) with the column mean — as in C4
  for (j in confounds) {
    v <- cm[[j]]
    if (anyNA(v)) { v[is.na(v)] <- mean(v, na.rm = TRUE); set(cm, j = j, value = v) }
  }

  d <- file.path(OUT, sub); dir.create(d, recursive = TRUE, showWarnings = FALSE)
  fwrite(cm, file.path(d, sprintf("%s_run-1_confounds.txt", sub)),
         sep = "\t", col.names = FALSE)
  ok <- ok + 1
}

cat(sprintf("wrote %d confound files -> %s\n", ok, OUT))
if (length(skipped)) {
  cat(sprintf("skipped %d:\n", length(skipped)))
  cat(paste0("  ", skipped, collapse = "\n"), "\n")
}
