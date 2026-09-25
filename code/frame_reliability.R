#!/usr/bin/env Rscript
# =============================================================================
# frame_reliability.R — between-participant reliability of the FRAME contrast.
#
#   Rscript code/frame_reliability.R [variant]        # default A
#
# WHY. Every between-participant test on subject-level BOLD in this study is bounded by
# measurement reliability rather than by sample size, and reliability_icc.R establishes
# that for the 13 first-level copes. The frame contrast is not among them: it is not a
# first-level cope at all, but a post-hoc linear combination reconstructed at run level
# by frame_main_effect_fe.sh,
#
#     frame = (cope5 + cope6 - cope7 - cope8) / 2
#
# so its reliability has never been estimated. That matters because the frame covariate
# analysis (code/frame_covariate.sh) asks a between-participant question of it, and a null
# there is uninterpretable until we know whether the measure can order participants at all.
#
# Estimator is identical to reliability_icc.R: ICC(2,1) across the four runs, projected to
# the four-run mean by Spearman-Brown, in the same independent anatomical ROIs, restricted
# to participants with four complete runs.
#
# Writes: group/frame_reliability.txt
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(RNifti) })
ROOT <- Sys.getenv("MINDLOCK_ROOT", unset = "/media/normega/BigStore/Mindlock")
V    <- (\(a) if (length(a)) a[1] else "A")(commandArgs(trailingOnly = TRUE))
RES  <- file.path(ROOT, "fsl_results", V)
ROI  <- file.path(ROOT, "group", "roi")
con <- file(file.path(ROOT, "group", "frame_reliability.txt"), "w"); sink(con, split = TRUE)
cat("Between-participant reliability of the FRAME contrast (Decentered - Analytic)\n")
cat("Reconstructed per run as (cope5 + cope6 - cope7 - cope8) / 2, matching\n")
cat("frame_main_effect_fe.sh. Estimator identical to reliability_icc.R.\n")
cat("Generated:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")

ROIS <- list("Insula, anatomical (independent)"     = "ins_anat.nii.gz",
             "L SPL/postcentral, anat (indep)"      = "spl_postc_L_anat.nii.gz",
             "Supramarginal/angular, anat (indep)"  = "smg_ang_anat.nii.gz",
             "H2 cluster (functional, circular)"    = "h2_cluster.nii.gz")
masks <- lapply(ROIS, function(f) as.vector(readNifti(file.path(ROI, f))) > 0)

subs <- basename(Sys.glob(file.path(RES, "sub-*")))
runs4 <- Filter(function(s) {
  fe <- Sys.glob(file.path(RES, s, paste0(s, "_run-*.feat")))
  length(fe) == 4L && all(vapply(fe, function(r)
    all(file.exists(file.path(r, "stats", paste0("cope", 5:8, ".nii.gz")))), TRUE))
}, subs)
cat(sprintf("participants with four complete runs: %d\n\n", length(runs4)))

# frame value per participant per run, averaged over each ROI
vals <- rbindlist(lapply(runs4, function(s) {
  fe <- sort(Sys.glob(file.path(RES, s, paste0(s, "_run-*.feat"))))
  rbindlist(lapply(seq_along(fe), function(i) {
    cp <- lapply(5:8, function(c)
      as.vector(readNifti(file.path(fe[i], "stats", sprintf("cope%d.nii.gz", c)))))
    fr <- (cp[[1]] + cp[[2]] - cp[[3]] - cp[[4]]) / 2
    rbindlist(lapply(names(masks), function(rn)
      data.table(sub = s, run = i, roi = rn, v = mean(fr[masks[[rn]]], na.rm = TRUE))))
  }))
}))

icc21 <- function(M) {
  M <- M[complete.cases(M), , drop = FALSE]
  n <- nrow(M); k <- ncol(M); gm <- mean(M)
  MSR <- k * sum((rowMeans(M) - gm)^2) / (n - 1)
  MSC <- n * sum((colMeans(M) - gm)^2) / (k - 1)
  MSE <- sum((M - outer(rowMeans(M), colMeans(M), "+") + gm)^2) / ((n - 1) * (k - 1))
  i <- (MSR - MSE) / (MSR + (k - 1) * MSE + k * (MSC - MSE) / n)
  list(n = n, icc = i, sb = k * i / (1 + (k - 1) * i),
       split = cor(rowMeans(M[, c(1, 3)]), rowMeans(M[, c(2, 4)])))
}

cat(sprintf("%-38s %6s %8s %8s %9s %9s\n", "ROI", "n", "ICC2,1", "SB(4)", "split-r", "ceiling"))
for (rn in names(masks)) {
  M <- as.matrix(dcast(vals[roi == rn], sub ~ run, value.var = "v")[, -1])
  r <- icc21(M)
  ceil <- if (r$sb > 0) sqrt(r$sb * 0.85) else NA_real_
  cat(sprintf("%-38s %6d %8.3f %8.3f %9.3f %9s\n", rn, r$n, r$icc, r$sb, r$split,
              if (is.na(ceil)) "NA" else sprintf("%.3f", ceil)))
}
cat("\n'ceiling' = sqrt(SB(4) * 0.85), the largest brain-behaviour correlation observable\n")
cat("given a behavioural measure of reliability .85. A non-positive ICC means the measure\n")
cat("has no detectable between-participant variance and cannot support ANY between-\n")
cat("participant correlation at any sample size.\n")
sink(); close(con)
