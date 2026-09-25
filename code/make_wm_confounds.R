#!/usr/bin/env Rscript
# make_wm_confounds.R — build the MODEL C confound set: the registered 20 regressors
# plus fMRIPrep's mean `white_matter` timeseries, written to FSL/confounds_wm/.
#
# WHY. H1 Suicide>Neutral is 64% white matter. That signal is task-locked
# (corr(white_matter, Suicide-Neutral design) mean r = +0.037, t(200) = +3.90,
# p = 1.3e-4 over 201 runs), is NOT explained by motion (r = -0.16 with mean FD,
# p = .24), and does not decay with distance from grey matter — it STRENGTHENS
# (t = +3.48 at >=3.4 mm from GM, t = +4.04 at >=6.8 mm, where the mask is 100%
# deep cerebral white matter). It is also anatomically structured: 67.9% of it falls
# in named JHU tracts against a 26.8% base rate.
#
# That is consistent with EITHER a physiological confound OR genuine white-matter
# BOLD, which is real if low-amplitude. Regressing `white_matter` out removes it BY
# CONSTRUCTION and so cannot distinguish the two — that is the point of running this
# model alongside model B (temporal derivatives), which instead tests whether the
# response is DELAYED, the signature of white-matter BOLD.
#
# Model C is therefore the "assume it is noise" arm. It is a SENSITIVITY analysis.
# The registered 20-regressor model stays primary and is not touched: this writes to
# a separate directory and never overwrites FSL/confounds/.
#
# Column order is byte-identical to C4_Create_FSL_EVs.R for the first 20 columns, so
# model A and model C differ in exactly one regressor.
suppressPackageStartupMessages({ library(data.table) })

ROOT <- Sys.getenv("MINDLOCK_ROOT", unset = "/media/normega/BigStore/Mindlock")
FP   <- file.path(ROOT, "fmriprep")
OUT  <- file.path(ROOT, "FSL", "confounds_wm")
REG  <- file.path(ROOT, "FSL", "confounds")

# EXACTLY the registered order (C4_Create_FSL_EVs.R), then white_matter appended.
confounds <- c(
  "trans_x", "trans_x_derivative1",
  "trans_y", "trans_y_derivative1",
  "trans_z", "trans_z_derivative1",
  "rot_x",   "rot_x_derivative1",
  "rot_y",   "rot_y_derivative1",
  "rot_z",   "rot_z_derivative1",
  "csf",     "framewise_displacement",
  "a_comp_cor_00", "a_comp_cor_01", "a_comp_cor_02",
  "a_comp_cor_03", "a_comp_cor_04", "a_comp_cor_05",
  "white_matter"
)
stopifnot(length(confounds) == 21)

tsvs <- Sys.glob(file.path(FP, "sub-*", "ses-*", "func",
                           "*task-IMAGEN_run-*_desc-confounds_timeseries.tsv"))
cat(sprintf("found %d task confound tsvs\n", length(tsvs)))
if (!length(tsvs)) stop("no task confound tsvs found under ", FP)

dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
ok <- 0; warn <- 0; checked <- 0

for (tsv in tsvs) {
  b   <- basename(tsv)
  sub <- sub("^(sub-[0-9A-Za-z]+)_.*$", "\\1", b)
  run <- as.integer(sub("^.*_run-0*([0-9]+)_desc.*$", "\\1", b))
  tag <- sprintf("%s_run-%d", sub, run)

  ct   <- fread(tsv)
  miss <- setdiff(confounds, names(ct))
  if (length(miss)) {
    warning(sprintf("%s missing: %s", tag, paste(miss, collapse = ", "))); warn <- warn + 1
  }
  use <- intersect(confounds, names(ct))
  cm  <- ct[, ..use]
  # Same NA policy as the registered set: column mean (FD row 1 and t=1 derivatives).
  for (cn in names(cm)) {
    v <- suppressWarnings(as.numeric(cm[[cn]]))
    v[is.na(v)] <- mean(v, na.rm = TRUE)
    cm[[cn]] <- v
  }

  # Verify the first 20 columns reproduce the registered file byte-for-byte in value,
  # so any difference in results is attributable to white_matter alone.
  regf <- file.path(REG, sub, paste0(tag, "_confounds.txt"))
  if (file.exists(regf)) {
    old <- as.matrix(fread(regf))
    new <- as.matrix(cm)[, seq_len(min(20L, ncol(cm))), drop = FALSE]
    if (nrow(old) == nrow(new) && ncol(old) == ncol(new)) {
      if (max(abs(old - new)) > 1e-6)
        stop(sprintf("%s: first 20 columns differ from the registered set", tag))
      checked <- checked + 1
    }
  }

  d <- file.path(OUT, sub); dir.create(d, showWarnings = FALSE, recursive = TRUE)
  fwrite(cm, file.path(d, paste0(tag, "_confounds.txt")), sep = " ", col.names = FALSE)
  ok <- ok + 1
}

cat(sprintf("wrote %d confound files (%d columns) -> %s\n", ok, length(confounds), OUT))
cat(sprintf("verified first-20-column match against the registered set for %d runs\n", checked))
cat(sprintf("%d warnings\n", warn))
