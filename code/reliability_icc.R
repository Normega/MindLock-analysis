#!/usr/bin/env Rscript
# reliability_icc.R — run-to-run reliability of the subject-level contrast estimates.
#
# WHY THIS MATTERS MORE THAN ANOTHER TEST. Every whole-brain covariate test (H3) is
# null, and so are the ROI and small-volume follow-ups. There are two very different
# reasons that can happen: the association does not exist, or the brain measure is too
# unreliable to carry one. An observed brain-behaviour correlation is bounded by
#
#     |r_observed|  <=  sqrt( reliability_brain * reliability_behaviour )
#
# so if the reliability of the subject-level cope is low, no sample size available here
# could have found the effect, and "null" means "uninformative", not "absent". That is
# a materially different sentence in a manuscript, and it is answerable from data
# already on disk: 51 participants have all 4 runs.
#
# WHAT IS COMPUTED, per contrast x ROI:
#   ICC(2,1)  single-run reliability, two-way random effects, absolute agreement.
#             Participants and runs both random; runs are interchangeable here.
#   ICC(3,1)  consistency variant, reported alongside because ICC(2,1) is penalised by
#             run-to-run mean shifts (scanner drift, session effects) that do not
#             threaten a between-participant correlation.
#   Spearman-Brown projection of ICC(2,1) to the 4-run average, which IS the quantity
#   entering the group analysis:  r_4 = 4*ICC / (1 + 3*ICC)
#   Split-half (runs 1,3 vs 2,4) as an independent check on the same quantity.
#   The implied attenuation ceiling on a brain-behaviour r, assuming a scale
#   reliability of 0.85 (typical published alpha for RRS-10 / FFMQ; stated, not fitted).
#
# ROIs. H2roi and sph1 are defined FROM the group H2 result, so they are circular with
# respect to that effect and their reliability is optimistic — but they are exactly the
# ROIs the rumination analyses used, so their reliability is the relevant number. The
# anatomical insula ROI is independent of any contrast and is the honest comparison.
#
# Balanced 4-run participants only (51 of 55): ICC is not defined for ragged designs
# without a mixed model, and dropping 4 participants is cheaper than the assumption.
#
# Writes: group/reliability_icc.txt
suppressPackageStartupMessages({ library(RNifti); library(data.table) })

ROOT <- Sys.getenv("MINDLOCK_ROOT", unset = "/media/normega/BigStore/Mindlock")

# Optional first argument selects the first-level MODEL: "" (registered, default),
# "B" (canonical + temporal derivatives) or "C" (canonical + white_matter regressor).
# Re-running this per model turns reliability into a MODEL-SELECTION criterion that is
# independent of any significance test: a noise source shared across participants can
# inflate a group-level effect while degrading between-participant reliability, so ICC
# discriminates where a p-value cannot.
#
# The ROIs are deliberately held FIXED at those defined from the registered model, so
# that a change in ICC is attributable to the first-level model alone and not to the
# ROI moving underneath it.
MODEL <- (\(a) if (length(a) && nzchar(a[1])) toupper(a[1]) else "")(commandArgs(trailingOnly = TRUE))
stopifnot(MODEL %in% c("", "B", "C"))
RES  <- file.path(ROOT, if (MODEL == "") "fsl_results" else paste0("fsl_results_model", MODEL), "A")
OUT  <- file.path(ROOT, "group",
                  if (MODEL == "") "reliability_icc.txt" else sprintf("reliability_icc_model%s.txt", MODEL))
if (!dir.exists(RES)) stop("no first-level results at ", RES,
                           " — has model ", MODEL, " finished? (see FSL/logs/model_bc.log)")
SCALE_REL <- 0.85

# Contrasts 1-4 are all DIFFERENCE scores; 5-8 are the four cell betas. Both are included
# because the difference-score logic that destroyed the H4 coupling covariate predicts the
# cells should be more reliable — a prediction worth testing rather than assuming, since it
# decides whether a within-condition covariate analysis is worth running at all.
#
# CAVEAT that must travel with any high cell reliability: a cell beta is an ABSOLUTE
# amplitude, so stable between-participant differences in global signal, scaling or motion
# inflate it without reflecting a regional response. That is precisely why E1 failed. High
# reliability here is therefore necessary but not sufficient for a usable covariate measure.
COPES <- list("cope1 (H1 Suicide-Neutral)"          = 1L,
              "cope2 (H2 Dec-Anal interaction)"     = 2L,
              "cope3 (Decentered reactivity)"       = 3L,
              "cope4 (Analytic reactivity)"         = 4L,
              "cope5 CELL Dec x Neutral"            = 5L,
              "cope6 CELL Dec x Suicide"            = 6L,
              "cope7 CELL Anal x Neutral"           = 7L,
              "cope8 CELL Anal x Suicide"           = 8L)

ROI <- file.path(ROOT, "group", "roi")
ROIS <- list(
  # --- circular: the corrected clusters the published tests actually used --------
  "H1 cluster (functional, circular)"  = file.path(ROI, "h1_cluster.nii.gz"),
  "H2 cluster (functional, circular)"  = file.path(ROI, "h2_cluster.nii.gz"),
  "X_H4conn cluster (circular)"        = file.path(ROI, "xh4_cluster.nii.gz"),
  "L-insula 6mm sphere (Fig 4)"        = file.path(ROOT,"figures/figdata/A/roi/sph1.nii.gz"),
  # --- independent: anatomical parcels over the same territory -------------------
  "Insula, anatomical (independent)"   = file.path(ROI, "ins_anat.nii.gz"),
  "L SPL/postcentral, anat (indep)"    = file.path(ROI, "spl_postc_L_anat.nii.gz"),
  "Supramarginal/angular, anat (indep)"= file.path(ROI, "smg_ang_anat.nii.gz"))

# Fail loudly. This list previously pointed its ONLY independent ROI at /tmp and then
# filtered on file.exists(), so a missing mask silently produced a table of circular
# ROIs only — which reads exactly like a complete result. Build them with
# code/make_result_rois.sh.
miss <- names(ROIS)[!file.exists(unlist(ROIS))]
if (length(miss))
  stop("missing ROI mask(s): ", paste(miss, collapse = ", "),
       "\n  run: bash code/make_result_rois.sh A")
roi_idx <- lapply(ROIS, function(p) which(as.vector(readNifti(p)) > 0.5))

# ---- participants with exactly 4 runs ----------------------------------------
subs <- sort(basename(list.dirs(RES, recursive = FALSE)))
subs <- subs[grepl("^sub-", subs)]
runsof <- function(s) sort(Sys.glob(file.path(RES, s, paste0(s, "_run-*.feat"))))
bal <- subs[vapply(subs, function(s) length(runsof(s)) == 4L, logical(1))]
cat(sprintf("participants: %d total, %d with all 4 runs (used)\n", length(subs), length(bal)))
# Refuse to write anything on a partial tree. Without this, running against a model
# whose first level is still in flight produces a full-looking table of NaN with n = 0,
# which is far more dangerous than an error — it survives on disk and reads as a result.
if (length(bal) < 40)
  stop(sprintf("only %d participants have 4 complete runs under %s — first level unfinished; refusing to write %s",
               length(bal), RES, basename(OUT)))

# ---- extract ROI means: subject x run x cope x roi ---------------------------
key <- expand.grid(roi = names(ROIS), cope = names(COPES), stringsAsFactors = FALSE)
acc <- setNames(lapply(seq_len(nrow(key)), function(i) matrix(NA_real_, length(bal), 4)),
                paste(key$cope, key$roi, sep = " @ "))
for (si in seq_along(bal)) {
  rs <- runsof(bal[si])
  for (ri in seq_along(rs)) {
    for (cn in names(COPES)) {
      f <- file.path(rs[ri], "stats", sprintf("cope%d.nii.gz", COPES[[cn]]))
      if (!file.exists(f)) next
      v <- as.vector(readNifti(f))
      for (rn in names(ROIS))
        acc[[paste(cn, rn, sep = " @ ")]][si, ri] <- mean(v[roi_idx[[rn]]], na.rm = TRUE)
    }
  }
  if (si %% 10 == 0) cat(sprintf("  ...%d/%d participants read\n", si, length(bal)))
}

# ---- ICC ---------------------------------------------------------------------
iccs <- function(M) {                      # M: n participants x k runs
  M <- M[complete.cases(M), , drop = FALSE]
  n <- nrow(M); k <- ncol(M)
  gm <- mean(M)
  MSR <- k * sum((rowMeans(M) - gm)^2) / (n - 1)          # between participants
  MSC <- n * sum((colMeans(M) - gm)^2) / (k - 1)          # between runs
  MSE <- (sum((M - outer(rowMeans(M), colMeans(M), "+") + gm)^2)) / ((n - 1) * (k - 1))
  icc21 <- (MSR - MSE) / (MSR + (k - 1) * MSE + k * (MSC - MSE) / n)
  icc31 <- (MSR - MSE) / (MSR + (k - 1) * MSE)
  sb    <- k * icc21 / (1 + (k - 1) * icc21)              # reliability of the 4-run mean
  h1 <- rowMeans(M[, c(1, 3), drop = FALSE]); h2 <- rowMeans(M[, c(2, 4), drop = FALSE])
  sh <- suppressWarnings(cor(h1, h2))
  list(n = n, icc21 = icc21, icc31 = icc31, sb = sb,
       split = sh, split_sb = 2 * sh / (1 + sh))
}

con <- file(OUT, "w")
wr <- function(...) { cat(sprintf(...), file = con); cat(sprintf(...)) }
wr("Run-to-run reliability of subject-level contrast estimates — Variant A\n")
wr("First-level model: %s\n", if (MODEL == "") "registered (primary)" else
     sprintf("model %s (%s)", MODEL,
             if (MODEL == "B") "canonical HRF + temporal derivatives" else "canonical HRF + white_matter"))
wr("Source: %s\n", RES)
wr("Generated by code/reliability_icc.R. %d participants with 4 complete runs.\n", length(bal))
wr("ICC(2,1)/ICC(3,1) are SINGLE-run. 'SB(4)' projects ICC(2,1) to the 4-run mean,\n")
wr("which is the estimate actually entering the group analysis.\n")
wr("'ceiling' = sqrt(SB(4) * %.2f), the largest brain-behaviour r observable given a\n", SCALE_REL)
wr("scale reliability of %.2f.\n\n", SCALE_REL)
wr("%-32s %-34s %6s %7s %7s %7s %8s %8s\n",
   "contrast", "ROI", "n", "ICC2,1", "ICC3,1", "SB(4)", "split-r", "ceiling")
for (cn in names(COPES)) for (rn in names(ROIS)) {
  r <- iccs(acc[[paste(cn, rn, sep = " @ ")]])
  ceil <- if (is.finite(r$sb) && r$sb > 0) sqrt(r$sb * SCALE_REL) else NA_real_
  wr("%-32s %-34s %6d %7.3f %7.3f %7.3f %8.3f %8.3f\n",
     cn, rn, r$n, r$icc21, r$icc31, r$sb, r$split, ceil)
}
wr("\nNegative or near-zero ICC means between-participant variance is not distinguishable\n")
wr("from run-to-run noise: the measure does not reliably order participants, and a\n")
wr("between-participant correlation with it is not estimable at any N.\n")
close(con)
cat(sprintf("\nwrote %s\n", OUT))
