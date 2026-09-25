#!/usr/bin/env Rscript
# selection_bias_check.R — is the H4xH2 decomposition correlation an effect size, or a
# selection artefact?
#
#   Rscript code/selection_bias_check.R [variant]      # default A
#
# THE PROBLEM. Methods_and_Results.md reports, inside the X_H4conn corrected cluster,
# r(coupling, cope4 Analytic reactivity) = -0.579 and r(coupling, cope3) = +0.414. That
# cluster was DEFINED by the coupling->cope2 covariate test surviving correction in these
# same 55 participants, and cope2 = cope4 - cope3. So the voxels were chosen partly
# because the correlation was large there, and the correlation is then quoted from those
# voxels. Any value obtained this way is biased upward in magnitude; it is a description
# of the selected voxels, not an estimate of the effect.
#
# This is not a hypothetical concern here. The companion reliability run
# (group/reliability_icc.txt) puts the attenuation ceiling on cope4 in that same cluster
# at 0.569 EVEN WITH the circular ROI and even granting the coupling measure a
# questionnaire-grade reliability of 0.85 — which for a connectivity difference score is
# far too generous. An observed |r| of 0.579 sits above its own ceiling. Something has to
# give, and selection is the obvious candidate.
#
# THREE ESTIMATES, from most to least biased:
#
#   1. CIRCULAR      — mean cope in the corrected cluster. Reproduces the published value
#                      and is reported only as the reference point.
#   2. ANATOMICAL    — mean cope in an independent Harvard-Oxford parcel over the same
#                      territory (left postcentral + superior parietal lobule). Defined
#                      without reference to any contrast, so unbiased, but diluted: the
#                      parcel is larger than the cluster and includes voxels with no
#                      effect.
#   3. CROSS-VALIDATED — the honest one. Split the participants in half; select voxels in
#                      half A by their coupling-cope2 correlation; measure the coupling-
#                      cope4 correlation in half B, whose data played no part in choosing
#                      the voxels. Repeated over many random splits.
#
# Selection is done on cope2 (matching what the published cluster was defined by) and
# scored on cope4/cope3 (matching what was then reported from it). Voxel count is held at
# the real cluster's size so the comparison is like-for-like.
#
# Reads : group/<V>/X_H4conn_on_H2/design.{mat,keep}, fsl_results/<V>/*/fe/cope*.feat/,
#         group/roi/{xh4_cluster,spl_postc_L_anat}.nii.gz, group/<V>/group_mask.nii.gz
# Writes: group/selection_bias_check.txt
suppressPackageStartupMessages({ library(RNifti) })

ROOT <- Sys.getenv("MINDLOCK_ROOT", unset = "/media/normega/BigStore/Mindlock")
V    <- (\(a) if (length(a)) a[1] else "A")(commandArgs(trailingOnly = TRUE))
G    <- file.path(ROOT, "group", V)
RES  <- file.path(ROOT, "fsl_results", V)
ROI  <- file.path(ROOT, "group", "roi")
OUT  <- file.path(ROOT, "group", "selection_bias_check.txt")
NSPLIT <- as.integer(Sys.getenv("NSPLIT", "500"))
set.seed(1)

D <- file.path(G, "X_H4conn_on_H2")
for (p in c(file.path(D, c("design.mat", "design.keep")),
            file.path(ROI, c("xh4_cluster.nii.gz", "spl_postc_L_anat.nii.gz")),
            file.path(G, "group_mask.nii.gz")))
  if (!file.exists(p)) stop("missing input: ", p,
                            "\n  (ROIs come from: bash code/make_result_rois.sh ", V, ")")

subs <- readLines(file.path(D, "design.keep"))
ln   <- readLines(file.path(D, "design.mat"))
mat  <- read.table(text = ln[(grep("^/Matrix", ln) + 1):length(ln)])
stopifnot(nrow(mat) == length(subs), ncol(mat) == 2)
cpl  <- mat[[2]]                      # z(coupling), the covariate randomise was given
cat(sprintf("%d participants, coupling covariate sd = %.3f\n", length(subs), sd(cpl)))

mask <- which(as.vector(readNifti(file.path(G, "group_mask.nii.gz"))) > 0.5)
rd <- function(s, ci) {
  f <- file.path(RES, s, sprintf("fe/cope%d.feat/cope1.nii.gz", ci))
  if (!file.exists(f)) stop("missing FE cope: ", f)
  as.vector(readNifti(f))[mask]
}
cat("reading FE copes (2, 3, 4)...\n")
Y <- lapply(c(cope2 = 2L, cope3 = 3L, cope4 = 4L),
            function(ci) do.call(rbind, lapply(subs, rd, ci = ci)))   # n x voxels

roi_in_mask <- function(f) {
  v <- as.vector(readNifti(f))[mask]
  which(v > 0.5)
}
IDX <- list(circular   = roi_in_mask(file.path(ROI, "xh4_cluster.nii.gz")),
            anatomical = roi_in_mask(file.path(ROI, "spl_postc_L_anat.nii.gz")))
K <- length(IDX$circular)

# Fisher CI on a single correlation.
rci <- function(r, n) {
  z <- atanh(r); s <- 1 / sqrt(n - 3)
  tanh(c(z - 1.96 * s, z + 1.96 * s))
}
# Column-wise correlation of a vector with every column of a matrix.
colcor <- function(x, M) {
  xc <- x - mean(x)
  Mc <- sweep(M, 2, colMeans(M))
  num <- as.vector(crossprod(xc, Mc))
  den <- sqrt(sum(xc^2) * colSums(Mc^2))
  ifelse(den > 0, num / den, NA_real_)
}

con <- file(OUT, "w")
wr <- function(...) { cat(sprintf(...), file = con); cat(sprintf(...)) }
wr("Selection-bias check on the H4xH2 decomposition — variant %s\n", V)
wr("Generated by code/selection_bias_check.R. N = %d, %d random splits.\n",
   length(subs), NSPLIT)
wr("Covariate: z(coupling) = design.mat col 2 of X_H4conn_on_H2 (the covariate randomise used).\n")
wr("Voxel budget for the cross-validated selection is held at the real cluster size, k = %d.\n\n", K)

wr("1. FIXED ROIs\n")
wr("%-12s %-30s %8s %8s %8s %20s\n", "cope", "ROI", "k", "r", "p", "95% CI")
for (cn in c("cope4", "cope3", "cope2")) for (rn in names(IDX)) {
  y <- rowMeans(Y[[cn]][, IDX[[rn]], drop = FALSE])
  ct <- cor.test(cpl, y)
  wr("%-12s %-30s %8d %8.3f %8.4f   [%+.3f, %+.3f]\n", cn,
     if (rn == "circular") "X_H4conn cluster (CIRCULAR)" else "L SPL/postcentral (indep.)",
     length(IDX[[rn]]), unname(ct$estimate), ct$p.value, ct$conf.int[1], ct$conf.int[2])
}

wr("\n2. CROSS-VALIDATED (select in half A on cope2, score in half B)\n")
n <- length(subs); half <- n %/% 2
cv <- list(cope4 = numeric(0), cope3 = numeric(0), cope2 = numeric(0))
for (it in seq_len(NSPLIT)) {
  a <- sample.int(n, half); b <- setdiff(seq_len(n), a)
  # Select on the SAME quantity the published cluster was defined by: the negative tail
  # of the coupling-cope2 correlation ("more coupling -> less differentiation").
  r_a <- colcor(cpl[a], Y$cope2[a, , drop = FALSE])
  sel <- order(r_a, na.last = NA)[seq_len(K)]          # most negative in half A
  for (cn in names(cv)) {
    y <- rowMeans(Y[[cn]][b, sel, drop = FALSE])
    cv[[cn]] <- c(cv[[cn]], suppressWarnings(cor(cpl[b], y)))
  }
}
wr("%-12s %8s %8s %20s %10s\n", "cope", "mean r", "median", "95% of splits", "n(|r| sig)")
for (cn in c("cope4", "cope3", "cope2")) {
  v <- cv[[cn]][is.finite(cv[[cn]])]
  crit <- 1.96 / sqrt(length(b) - 3)                   # |z| > 1.96 in the held-out half
  wr("%-12s %8.3f %8.3f   [%+.3f, %+.3f] %9.0f%%\n", cn, mean(v), median(v),
     quantile(v, .025), quantile(v, .975), 100 * mean(abs(atanh(v)) > crit))
}

wr("\n3. WHOLE-MASK (no selection at all, for scale)\n")
for (cn in c("cope4", "cope3", "cope2")) {
  y <- rowMeans(Y[[cn]])
  ct <- cor.test(cpl, y)
  wr("   %-8s r = %+.3f  p = %.3f   [%+.3f, %+.3f]\n", cn, unname(ct$estimate),
     ct$p.value, ct$conf.int[1], ct$conf.int[2])
}

wr("\nHow to read this. Row 1's CIRCULAR line is the published number and is expected to\n")
wr("be the largest: it is measured where the effect was found. The CROSS-VALIDATED block\n")
wr("is the estimate that generalises. The gap between them is selection bias, not\n")
wr("disagreement, and it is the quantity that should be quoted when the effect size is\n")
wr("used to argue for a shared mechanism.\n")
close(con)
cat(sprintf("\nwrote %s\n", OUT))
