#!/usr/bin/env Rscript
# coupling_reliability.R — test-retest reliability of the H4 coupling measure, and what
# it does to the attenuation ceilings.
#
#   fslpython code/build_connectivity.py --per-run     # produces the input
#   Rscript code/coupling_reliability.R
#
# WHY. group/reliability_icc.txt bounds every brain-behaviour correlation by
#
#     |r_observed| <= sqrt( reliability_brain * reliability_other )
#
# and has been assuming reliability_other = 0.85 throughout. That number is a published
# alpha for RRS-10 / FFMQ — appropriate for the H3 questionnaire covariates, and NOT
# appropriate for H4 coupling, which is a between-network correlation DIFFERENCE score
# (z_Decentered - z_Analytic). Difference scores subtract the shared, reliable part of two
# measures and keep the noise, so their reliability is routinely far below either parent.
# Until it is measured, every ceiling quoted for the X_H4conn analysis is an unknown
# amount too generous.
#
# The default connectivity output cannot answer this: it concatenates all four runs'
# blocks into ONE correlation per cell, so it contains no run-to-run variance at all.
# Hence --per-run.
#
# WHAT IS ESTIMATED. ICC(2,1) across runs for the confirmatory H4 cell
# (DMN_pfc:ECN_pfc, maintenance window, median signal, content collapsed), for each mode
# separately and for the difference that is actually used as the covariate. Spearman-Brown
# projects to the 4-run measure, which is what entered the group analysis. Same estimator
# as reliability_icc.R.
#
# ONE APPROXIMATION, STATED. The published covariate is a single correlation over
# concatenated blocks; the SB(4) projection describes the reliability of an AVERAGE of
# four per-run estimates. Concatenating is somewhat better than averaging, so SB(4) is
# mildly conservative as a description of the published measure. The agreement check at
# the end quantifies how close the two constructions are in practice.
#
# Reads : group/connectivity/connectivity_per_run.csv
#         group/A/X_H4conn_on_H2/design.{mat,keep}  (the covariate as actually used)
#         group/reliability_icc.txt                 (brain-side SB(4), for the ceilings)
# Writes: group/coupling_reliability.txt
suppressPackageStartupMessages({ library(data.table) })

ROOT <- Sys.getenv("MINDLOCK_ROOT", unset = "/media/normega/BigStore/Mindlock")
SRC  <- file.path(ROOT, "group", "connectivity", "connectivity_per_run.csv")
DSN  <- file.path(ROOT, "group", "A", "X_H4conn_on_H2")
OUT  <- file.path(ROOT, "group", "coupling_reliability.txt")
if (!file.exists(SRC))
  stop("missing ", SRC, "\n  run: fslpython code/build_connectivity.py --per-run")

ALL <- fread(SRC)[window == "maint" & signal == "med" & content == "all"]
stopifnot(nrow(ALL) > 0)
HYPS <- c(H4 = "DMN_pfc:ECN_pfc", H5a = "SMN:SAL", H5b = "VIS:SAL")

# Per-hypothesis wide table of per-run z, plus the difference that H4/H5 test.
mkwide <- function(hyp) {
  W <- dcast(ALL[hypothesis == hyp], subject + run ~ mode, value.var = "z")
  W[, diff := Decentered - Analytic]
  W[!is.na(Decentered) & !is.na(Analytic)]
}
# Balanced 4-run participants only, as in reliability_icc.R: ICC is not defined for a
# ragged design without a mixed model.
bal <- function(W) { cnt <- W[, .N, by = subject][N == 4L, subject]
                     W[subject %in% cnt][order(subject, run)] }
W <- mkwide("H4"); B <- bal(W)
cat(sprintf("%d subject-runs; %d participants with all 4 runs in both modes (H4)\n",
            nrow(W), uniqueN(B$subject)))

# Same estimator as reliability_icc.R::iccs().
iccs <- function(M) {
  M <- M[complete.cases(M), , drop = FALSE]
  n <- nrow(M); k <- ncol(M); gm <- mean(M)
  MSR <- k * sum((rowMeans(M) - gm)^2) / (n - 1)
  MSC <- n * sum((colMeans(M) - gm)^2) / (k - 1)
  MSE <- sum((M - outer(rowMeans(M), colMeans(M), "+") + gm)^2) / ((n - 1) * (k - 1))
  icc21 <- (MSR - MSE) / (MSR + (k - 1) * MSE + k * (MSC - MSE) / n)
  icc31 <- (MSR - MSE) / (MSR + (k - 1) * MSE)
  sb <- k * icc21 / (1 + (k - 1) * icc21)
  h1 <- rowMeans(M[, c(1, 3), drop = FALSE]); h2 <- rowMeans(M[, c(2, 4), drop = FALSE])
  list(n = n, icc21 = icc21, icc31 = icc31, sb = sb, split = cor(h1, h2))
}
wide <- function(col) as.matrix(dcast(B, subject ~ run, value.var = col)[, -1])

# READ ACROSS, NOT TYPED. Same trap as code/e2_reliability.R had: these four SB(4) values were
# hardcoded while the surrounding text claimed they were "read across from
# group/reliability_icc.txt". They then went stale when the result ROIs were rebuilt at N = 56.
RELF <- file.path(ROOT, "group", "reliability_icc.txt")
if (!file.exists(RELF))
  stop("need group/reliability_icc.txt — run code/reliability_icc.R first")
RL <- readLines(RELF)
sb4 <- function(cope, roi) {
  h <- grep(paste0("^", cope), RL, value = TRUE)
  h <- grep(roi, h, value = TRUE, fixed = TRUE)
  if (!length(h)) stop("no reliability row for ", cope, " / ", roi)
  f <- strsplit(trimws(h[1]), "\\s{2,}")[[1]]
  as.numeric(f[length(f) - 2])
}
SB4_XH4_C4 <- sb4("cope4", "X_H4conn cluster (circular)")
SB4_SPL_C4 <- sb4("cope4", "L SPL/postcentral, anat (indep)")
BRAIN <- c("cope4 @ X_H4conn cluster (circular)"   = SB4_XH4_C4,
           "cope4 @ L SPL/postcentral (indep.)"    = SB4_SPL_C4,
           "cope3 @ X_H4conn cluster (circular)"   = sb4("cope3", "X_H4conn cluster (circular)"),
           "cope2 @ X_H4conn cluster (circular)"   = sb4("cope2", "X_H4conn cluster (circular)"))

con <- file(OUT, "w")
wr <- function(...) { cat(sprintf(...), file = con); cat(sprintf(...)) }
wr("Test-retest reliability of the connectivity measures behind H4, H5a and H5b\n")
wr("Maintenance window, median signal, content collapsed (the confirmatory cell).\n")
wr("H4 = DMN_pfc:ECN_pfc, H5a = SMN:SAL, H5b = VIS:SAL. Fisher-z.\n")
wr("Generated by code/coupling_reliability.R from connectivity_per_run.csv and\n")
wr("connectivity_halves.csv (build_connectivity.py --per-run / --halves).\n\n")
wr("Each pair's DIFFERENCE (Dec - Anal) is the per-participant effect H4/H5 test, and\n")
wr("for H4 it is additionally used as a between-participant covariate (X_H4conn_on_H2).\n\n")
wr("%-6s %-34s %6s %8s %8s %8s %9s\n",
   "pair", "measure", "n", "ICC2,1", "ICC3,1", "SB(4)", "split-r")
REL <- list()
for (hyp in names(HYPS)) {
  Bh <- bal(mkwide(hyp))
  if (!nrow(Bh)) next
  wideh <- function(col) as.matrix(dcast(Bh, subject ~ run, value.var = col)[, -1])
  for (nm in c("Decentered", "Analytic", "diff")) {
    r <- iccs(wideh(nm))
    if (hyp == "H4") REL[[nm]] <- r$sb
    wr("%-6s %-34s %6d %8.3f %8.3f %8.3f %9.3f\n", hyp,
       if (nm == "diff") "DIFFERENCE (Dec - Anal)" else nm,
       r$n, r$icc21, r$icc31, r$sb, r$split)
  }
}

# --- halves: the same question, on the published construction ------------------
# Runs 1+3 vs 2+4, each half a CONCATENATED estimate over ~2x a single run's data. This
# answers the obvious objection to the per-run table above — that single runs are simply
# too short to estimate a correlation — because each half is built exactly the way the
# published covariate is built, only from half the runs. Spearman-Brown steps the
# half-length reliability up to the full four-run measure.
HALF <- file.path(ROOT, "group", "connectivity", "connectivity_halves.csv")
sb_half <- NA_real_
if (file.exists(HALF)) {
  HALLL <- fread(HALF)[window == "maint" & signal == "med" & content == "all"]
  wr("\nSPLIT-HALF on concatenated halves (runs 1+3 vs 2+4)\n")
  wr("%-6s %-34s %6s %12s %10s\n", "pair", "measure", "n", "half-half r", "SB full")
  for (hyp in names(HYPS)) {
    HW <- dcast(HALLL[hypothesis == hyp], subject + run ~ mode, value.var = "z")
    HW[, diff := Decentered - Analytic]
    HW <- HW[!is.na(diff)]
    keep <- HW[, .N, by = subject][N == 2L, subject]
    if (!length(keep)) next
    for (v in c("Decentered", "Analytic", "diff")) {
      hv <- dcast(HW[subject %in% keep], subject ~ run, value.var = v)
      rr <- cor(hv[[2]], hv[[3]], use = "complete.obs")
      sbf <- 2 * rr / (1 + rr)
      if (v == "diff" && hyp == "H4") sb_half <<- sbf
      wr("%-6s %-34s %6d %12.3f %10.3f\n", hyp,
         if (v == "diff") "DIFFERENCE (Dec - Anal)" else v, nrow(hv), rr, sbf)
    }
  }
  HW <- dcast(HALLL[hypothesis == "H4"], subject + run ~ mode, value.var = "z")
  HW[, diff := Decentered - Analytic]; HW <- HW[!is.na(diff)]
  hb <- dcast(HW[subject %in% HW[, .N, by = subject][N == 2L, subject]],
              subject ~ run, value.var = "diff")
  # A point estimate near zero should not be quoted as "exactly zero". The honest claim
  # is the OPTIMISTIC end of the interval: even granting the covariate the best
  # reliability its own data will support, how large a correlation could it carry?
  hv  <- dcast(HW[subject %in% hb$subject], subject ~ run, value.var = "diff")
  rr  <- cor(hv[[2]], hv[[3]], use = "complete.obs"); n <- nrow(hv)
  hi  <- tanh(atanh(rr) + 1.96 / sqrt(n - 3))
  sb_hi <- 2 * hi / (1 + hi)
  wr("\nUpper 95%% bound on the difference score's half-half r: %+.3f -> SB full %.3f.\n",
     hi, sb_hi)
  wr("Even at that optimistic end, the ceiling on a correlation with cope4 in the\n")
  wr("independent anatomical ROI (SB4 = %.3f) is sqrt(%.3f * %.3f) = %.3f.\n",
     SB4_SPL_C4, SB4_SPL_C4, sb_hi, sqrt(SB4_SPL_C4 * max(sb_hi, 0)))
  # Read across rather than typed: these three came from group/selection_bias_check.txt and
  # were hardcoded here, so they drifted from it when the sample changed.
  sb <- file.path(ROOT, "group", "selection_bias_check.txt")
  if (file.exists(sb)) {
    L <- readLines(sb)
    grab <- function(pat, col) {
      h <- grep(pat, L, value = TRUE)[1]
      if (is.na(h)) return(NA_real_)
      suppressWarnings(as.numeric(strsplit(trimws(h), "\\s+")[[1]][col]))
    }
    circ <- grab("^cope4 +X_H4conn cluster", 6)
    anat <- grab("^cope4 +L SPL/postcentral", 6)
    cv   <- grab("^cope4 +[-0-9]", 2)
    wr("Compare (group/selection_bias_check.txt): circular %.3f, independent anatomical %.3f,\n",
       circ, anat)
    wr("cross-validated %.3f. The gap between the first and the last is selection bias.\n", cv)
  } else {
    wr("Compare: see group/selection_bias_check.txt for the circular, anatomical and\n")
    wr("cross-validated estimates of the same association.\n")
  }
}

# --- agreement with the covariate randomise actually used ----------------------
subs <- readLines(file.path(DSN, "design.keep"))
ln   <- readLines(file.path(DSN, "design.mat"))
cpl  <- read.table(text = ln[(grep("^/Matrix", ln) + 1):length(ln)])[[2]]
avg  <- B[, .(m = mean(diff)), by = subject]
mm   <- merge(data.table(subject = subs, published = cpl), avg, by = "subject")
wr("\nAgreement between the 4-run AVERAGE of per-run differences and the published\n")
wr("concatenated covariate: r = %.3f over %d shared participants.\n",
   cor(mm$published, mm$m), nrow(mm))
wr("(High agreement means SB(4) above describes the published measure well.)\n")

# --- ceilings revisited --------------------------------------------------------
# Prefer the halves estimate: each half is built the same way the published covariate is,
# so it is the fairer number, and it rests on ~2x the participants.
SB_CPL <- if (is.finite(sb_half)) sb_half else REL[["diff"]]
wr("\nATTENUATION CEILINGS for the X_H4conn analysis, recomputed\n")
wr("ceiling = sqrt(SB4_brain * rel_coupling), rel_coupling = %.3f (MEASURED, not assumed;\n",
   SB_CPL)
wr("from the %s estimate). A non-positive reliability makes the ceiling undefined: a\n",
   if (is.finite(sb_half)) "split-half" else "per-run")
wr("measure with no detectable between-participant variance cannot support ANY\n")
wr("between-participant correlation, at any sample size.\n\n")
wr("%-38s %10s %12s %12s\n", "brain measure", "SB4_brain", "old ceiling", "NEW ceiling")
for (nm in names(BRAIN)) {
  old <- sqrt(BRAIN[[nm]] * 0.85)
  new <- if (SB_CPL > 0) sqrt(BRAIN[[nm]] * SB_CPL) else NA_real_
  wr("%-38s %10.3f %12.3f %12.3f\n", nm, BRAIN[[nm]], old, new)
}
wr("\nSB4_brain values are read across from group/reliability_icc.txt.\n")
close(con)
cat(sprintf("\nwrote %s\n", OUT))
