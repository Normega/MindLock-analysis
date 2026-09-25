#!/usr/bin/env Rscript
# beta_series_roi.R — the powered follow-up to the whole-brain beta-series null.
#
#   Rscript code/beta_series_roi.R [variant]      # default A
#
# WHY. The whole-brain beta-series tests returned nothing (best p_corr = .094 for distress,
# .108 for vividness). A whole-brain TFCE search over 162,004 voxels is a blunt instrument for
# an effect with an a priori location, and — as pre-declared before those maps existed — a null
# cannot be read as absence until the measure's own reliability is known. This script does both
# missing pieces:
#
#   1. SPLIT-HALF RELIABILITY OF THE SLOPE. Runs 1+3 against runs 2+4, each half giving 8 blocks
#      across 4 cells. If the per-participant slope does not replicate across halves, the group
#      test was underpowered by construction and the null is uninformative — the H5 situation.
#      Spearman-Brown steps the half-length value up to the full four-run slope.
#
#   2. ROI TESTS WITH A PRIORI TERRITORY. One-sample t on the slope averaged within regions
#      chosen for each rating on theoretical grounds, not from these maps:
#        distress  -> H2 cluster and anatomical insula (interoceptive/salience cortex, where
#                     the mode x content reactivity effect lives)
#        vividness -> H1 Neutral>Suicide cluster (precuneus/occipital, the imagery territory)
#                     and supramarginal/angular
#      The H2 and H1 clusters are circular with respect to their own group contrasts but NOT
#      with respect to a rating slope, which was never used to define them.
#
# A null that survives BOTH a reliable slope AND a powered ROI test is worth reporting as
# absence. A null with an unreliable slope is worth reporting as uninformative. The point of
# this script is to say which.
#
# Reads : fsl_results/<V>/*/<sub>_run-*.feat/stats/cope{5..8}.nii.gz, ratings, group/roi/
# Writes: group/beta_series_roi.txt
suppressPackageStartupMessages({ library(RNifti); library(data.table) })

ROOT <- Sys.getenv("MINDLOCK_ROOT", unset = "/media/normega/BigStore/Mindlock")
V    <- (\(a) if (length(a)) a[1] else "A")(commandArgs(trailingOnly = TRUE))
RES  <- file.path(ROOT, "fsl_results", V)
ROI  <- file.path(ROOT, "group", "roi")
OUT  <- file.path(ROOT, "group", "beta_series_roi.txt")
MIN_SD <- 0.25
CELL <- c(Sense_N = 5L, Sense_S = 6L, Judge_N = 7L, Judge_S = 8L)

ROIS <- list("H2 cluster"              = file.path(ROI, "h2_cluster.nii.gz"),
             "Insula, anatomical"      = file.path(ROI, "ins_anat.nii.gz"),
             "H1 Neutral>Suicide clu"  = file.path(ROI, "h1_neg_cluster.nii.gz"),
             "Supramarg/angular anat"  = file.path(ROI, "smg_ang_anat.nii.gz"))
miss <- names(ROIS)[!file.exists(unlist(ROIS))]
if (length(miss)) stop("missing ROI: ", paste(miss, collapse = ", "))
idx <- lapply(ROIS, function(p) which(as.vector(readNifti(p)) > 0.5))

B <- fread(file.path(ROOT, "repo/Data/BehavioralProcessed.csv"))
B <- B[trial_type == "FullBlock" & !is.na(imgrating) & !is.na(afrating)]
B[, cell := paste(frame, content, sep = "_")]

subs <- sort(basename(list.dirs(RES, recursive = FALSE)))
subs <- subs[grepl("^sub-", subs)]

# slope of ROI-mean beta on centred rating, with cell fixed effects
slope_for <- function(y, x, cell) {
  cen <- function(v) v - ave(v, cell, FUN = mean)
  xc <- cen(x); yc <- cen(y)
  if (sd(xc) < MIN_SD) return(NA_real_)
  sum(xc * yc) / sum(xc^2)
}

rows <- list()
for (s in subs) {
  runs <- sub("^.*_(run-\\d+)\\.feat$", "\\1",
              sort(basename(Sys.glob(file.path(RES, s, paste0(s, "_run-*.feat"))))))
  bs <- B[subid == s]; runs <- intersect(runs, unique(bs$run))
  if (length(runs) < 3) next
  key <- CJ(run = runs, cell = names(CELL), sorted = FALSE)
  M <- matrix(NA_real_, nrow(key), length(ROIS), dimnames = list(NULL, names(ROIS)))
  ok <- TRUE
  for (i in seq_len(nrow(key))) {
    f <- file.path(RES, s, sprintf("%s_%s.feat", s, key$run[i]), "stats",
                   sprintf("cope%d.nii.gz", CELL[[key$cell[i]]]))
    if (!file.exists(f)) { ok <- FALSE; break }
    v <- as.vector(readNifti(f))
    for (rn in names(ROIS)) M[i, rn] <- mean(v[idx[[rn]]], na.rm = TRUE)
  }
  if (!ok) next
  r <- merge(key, bs[, .(run, cell, distress = afrating, vividness = imgrating)],
             by = c("run", "cell"), sort = FALSE)
  setorderv(r, c("run", "cell")); setorderv(key, c("run", "cell"))
  hA <- key$run %in% c("run-1", "run-3"); hB <- !hA
  for (rating in c("distress", "vividness")) for (rn in names(ROIS)) {
    rows[[length(rows) + 1]] <- data.table(
      subject = s, rating = rating, roi = rn,
      full = slope_for(M[, rn], r[[rating]], key$cell),
      halfA = if (sum(hA) >= 8) slope_for(M[hA, rn], r[[rating]][hA], key$cell[hA]) else NA_real_,
      halfB = if (sum(hB) >= 8) slope_for(M[hB, rn], r[[rating]][hB], key$cell[hB]) else NA_real_)
  }
}
D <- rbindlist(rows)
cat(sprintf("%d participants with usable slopes\n", uniqueN(D$subject)))

con <- file(OUT, "w"); wr <- function(...) { cat(sprintf(...), file = con); cat(sprintf(...)) }
wr("Beta-series: slope reliability and a priori ROI tests\n")
wr("Generated by code/beta_series_roi.R. Follow-up to the whole-brain null\n")
wr("(distress best p_corr = .094, vividness .108).\n\n")

wr("=== 1. SPLIT-HALF RELIABILITY OF THE PER-PARTICIPANT SLOPE (runs 1+3 vs 2+4) ===\n")
wr("If the slope does not replicate within a participant, the group test was underpowered\n")
wr("by construction and its null is uninformative.\n\n")
wr("%-11s %-24s %5s %12s %10s\n", "rating", "ROI", "n", "half-half r", "SB full")
for (rt in c("distress", "vividness")) for (rn in names(ROIS)) {
  d <- D[rating == rt & roi == rn & is.finite(halfA) & is.finite(halfB)]
  if (nrow(d) < 10) next
  rr <- cor(d$halfA, d$halfB); sb <- 2 * rr / (1 + rr)
  wr("%-11s %-24s %5d %12.3f %10.3f\n", rt, rn, nrow(d), rr, sb)
}

wr("\n=== 2. ONE-SAMPLE TESTS OF THE SLOPE IN A PRIORI ROIs ===\n")
wr("Far more sensitive than a whole-brain search. Regions chosen on theory, not from these\n")
wr("maps: distress -> interoceptive/salience; vividness -> imagery territory.\n\n")
wr("%-11s %-24s %5s %10s %8s %8s %20s\n",
   "rating", "ROI", "n", "mean slope", "t", "p", "95% CI")
res <- list()
for (rt in c("distress", "vividness")) for (rn in names(ROIS)) {
  d <- D[rating == rt & roi == rn & is.finite(full)]
  if (nrow(d) < 10) next
  tt <- t.test(d$full)
  res[[length(res) + 1]] <- data.table(rating = rt, roi = rn, p = tt$p.value)
  wr("%-11s %-24s %5d %10.4f %8.2f %8.3f   [%+.4f, %+.4f]\n", rt, rn, nrow(d),
     mean(d$full), tt$statistic, tt$p.value, tt$conf.int[1], tt$conf.int[2])
}
R <- rbindlist(res); R[, p_fdr := p.adjust(p, "BH")]
wr("\nSmallest p = %.3f (%s, %s); FDR-adjusted %.3f. Surviving FDR < .05: %d of %d.\n",
   min(R$p), R$rating[which.min(R$p)], R$roi[which.min(R$p)], min(R$p_fdr),
   sum(R$p_fdr < .05), nrow(R))
close(con); cat(sprintf("\nwrote %s\n", OUT))
