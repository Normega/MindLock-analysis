#!/usr/bin/env Rscript
# beta_series_ratings.R — does BOLD track block-to-block distress and vividness?
#
#   Rscript code/beta_series_ratings.R [variant]      # default A
#
# THE ONLY ROUTE TO SUBJECTIVE EXPERIENCE THAT SURVIVES THIS DATASET'S CONSTRAINTS.
# Everything that failed (H3, E1, E2, the coupling covariate) asked a BETWEEN-participant
# question of a subject-level BOLD estimate with ICC ~ 0. This asks a WITHIN-participant
# question — does signal rise on the blocks a participant rated as more distressing or more
# vivid, given the condition — and tests the resulting slope as a group mean. Group-mean tests
# need no between-participant reliability, which is why H1, H2 and H4 stand.
#
# WHY NO FIRST-LEVEL RE-RUN IS NEEDED. Each run contains exactly ONE maintenance block per
# condition cell, so the run-level cell contrasts ARE single-block betas:
#   cope5 = Sense_N, cope6 = Sense_S, cope7 = Judge_N, cope8 = Judge_S
# Four runs therefore give 16 block betas per participant, pairing 1:1 with the 16 ratings.
# A parametric-modulator first level (model D) would estimate the same slope in one stage with
# a proper error structure and slightly better efficiency; this two-stage beta-series version
# answers the same question from data already on disk.
#
# CENTRING. Ratings and betas are both centred WITHIN subject x condition cell, which is
# algebraically identical to regressing beta on rating with cell fixed effects. Without it the
# modulator would largely re-encode the condition contrast — distress differs by 2.4 points
# between Suicide and Neutral — and the analysis would rediscover H1 rather than test anything
# new. After centring the modulator is orthogonal to condition by construction.
#
# PRE-DECLARED (repo/Docs/Pending_revisions_reliability.md, before any map existed):
#   * exclude a participant from a rating's test if their centred modulator has SD < 0.25;
#   * >= 3 usable runs required, since centring within 4 cells costs 4 df;
#   * exploratory and unregistered throughout.
#
# LIMITS, STATED UP FRONT. Sixteen blocks per participant with a within-cell SD of ~0.83 on a
# 1-7 scale is thin, so per-participant slopes are noisy. Ratings follow the block they
# describe, so this assumes the rating reflects that block. A null here would need the coupling
# maps' own reliability before it could be read as absence rather than as noise.
#
# Reads : fsl_results/<V>/*/<sub>_run-*.feat/stats/cope{5,6,7,8}.nii.gz
#         repo/Data/BehavioralProcessed.csv, group/<V>/group_mask.nii.gz
# Writes: group/<V>/BetaSeries_{distress,vividness}/  (slope maps + randomise output)
suppressPackageStartupMessages({ library(RNifti); library(data.table) })

ROOT <- Sys.getenv("MINDLOCK_ROOT", unset = "/media/normega/BigStore/Mindlock")
V    <- (\(a) if (length(a)) a[1] else "A")(commandArgs(trailingOnly = TRUE))
RES  <- file.path(ROOT, "fsl_results", V)
G    <- file.path(ROOT, "group", V)
WORK <- file.path(Sys.getenv("TMPDIR", "/tmp"), paste0("betaseries_", V))
MIN_SD <- 0.25      # pre-declared
MIN_RUNS <- 3L      # pre-declared
dir.create(WORK, showWarnings = FALSE, recursive = TRUE)

GM <- file.path(G, "group_mask.nii.gz")
stopifnot(file.exists(GM))
mask_img <- readNifti(GM)
mask <- which(as.vector(mask_img) > 0.5)
cat(sprintf("group mask: %d voxels\n", length(mask)))

CELL <- c(Sense_N = 5L, Sense_S = 6L, Judge_N = 7L, Judge_S = 8L)

B <- fread(file.path(ROOT, "repo/Data/BehavioralProcessed.csv"))
B <- B[trial_type == "FullBlock" & !is.na(imgrating) & !is.na(afrating)]
B[, cell := paste(frame, content, sep = "_")]

subs <- sort(basename(list.dirs(RES, recursive = FALSE)))
subs <- subs[grepl("^sub-", subs)]

slopes <- list(distress = list(), vividness = list())
kept   <- list(distress = character(), vividness = character())
dropped <- data.table(subject = character(), rating = character(), reason = character())

for (s in subs) {
  runs <- sort(basename(Sys.glob(file.path(RES, s, paste0(s, "_run-*.feat")))))
  runs <- sub("^.*_(run-\\d+)\\.feat$", "\\1", runs)
  bs   <- B[subid == s]
  runs <- intersect(runs, unique(bs$run))
  if (length(runs) < MIN_RUNS) {
    dropped <- rbind(dropped, data.table(subject = s, rating = "both",
                                         reason = sprintf("%d usable runs", length(runs))))
    next
  }
  # --- assemble the block series: rows = blocks, in a fixed (run, cell) order -----
  key <- CJ(run = runs, cell = names(CELL), sorted = FALSE)
  Y <- matrix(NA_real_, nrow(key), length(mask))
  ok <- TRUE
  for (i in seq_len(nrow(key))) {
    f <- file.path(RES, s, sprintf("%s_%s.feat", s, key$run[i]), "stats",
                   sprintf("cope%d.nii.gz", CELL[[key$cell[i]]]))
    if (!file.exists(f)) { ok <- FALSE; break }
    Y[i, ] <- as.vector(readNifti(f))[mask]
  }
  if (!ok) {
    dropped <- rbind(dropped, data.table(subject = s, rating = "both",
                                         reason = "missing run-level cell cope"))
    next
  }
  r <- merge(key, bs[, .(run, cell, distress = afrating, vividness = imgrating)],
             by = c("run", "cell"), sort = FALSE)
  setorderv(r, c("run", "cell"))
  setorderv(key, c("run", "cell"))
  stopifnot(nrow(r) == nrow(key), all(r$run == key$run), all(r$cell == key$cell))

  # centre BOTH within cell == regressing beta on rating with cell fixed effects
  cen <- function(v, g) v - ave(v, g, FUN = mean)
  Yc <- Y
  for (cl in unique(key$cell)) {
    ix <- which(key$cell == cl)
    Yc[ix, ] <- sweep(Y[ix, , drop = FALSE], 2, colMeans(Y[ix, , drop = FALSE]))
  }
  for (nm in c("distress", "vividness")) {
    x <- cen(r[[nm]], r$cell)
    if (sd(x) < MIN_SD) {
      dropped <- rbind(dropped, data.table(subject = s, rating = nm,
                        reason = sprintf("centred modulator SD %.2f < %.2f", sd(x), MIN_SD)))
      next
    }
    slopes[[nm]][[s]] <- as.vector(crossprod(x, Yc)) / sum(x^2)
    kept[[nm]] <- c(kept[[nm]], s)
  }
  if (length(kept$distress) %% 10 == 0) cat(sprintf("  ...%s\n", s))
}

cat(sprintf("\nkept: distress %d, vividness %d participants\n",
            length(kept$distress), length(kept$vividness)))
if (nrow(dropped)) { cat("dropped:\n"); print(dropped) }

## ---- write per-subject slope maps and merge -----------------------------------
for (nm in names(slopes)) {
  d <- file.path(G, paste0("BetaSeries_", nm)); dir.create(d, showWarnings = FALSE)
  files <- character()
  for (s in kept[[nm]]) {
    img <- array(0, dim(mask_img)); img[mask] <- slopes[[nm]][[s]]
    out <- file.path(WORK, sprintf("%s_%s.nii.gz", nm, s))
    writeNifti(asNifti(img, reference = mask_img), out)
    files <- c(files, out)
  }
  writeLines(kept[[nm]], file.path(d, "design.keep"))
  system2("fslmerge", c("-t", file.path(d, "cope4d.nii.gz"), files))
  cat(sprintf("%s: merged %d slope maps -> %s/cope4d.nii.gz\n", nm, length(files), d))
}
cat("\nnext: one-sample randomise on each cope4d (see code/beta_series_randomise.sh)\n")
