#!/usr/bin/env Rscript
# =============================================================================
# order_carryover_imaging.R — does block sequence or mode order account for H2 or H4?
#
#   Rscript code/order_carryover_imaging.R
#
# WHY. Every run was a rotation of one fixed cycle (Analytic-Neutral -> Analytic-Suicide ->
# Decentered-Neutral -> Decentered-Suicide; starting point rotated), and 45 of 56 participants
# met the analytic mode first. carryover_ratings.R showed no carry-over in the RATINGS. Both
# technical reviewers asked for the same checks on the brain measures. Each run has one block
# per condition, so the run-level condition estimates (cope5-8) ARE block-level estimates, and
# every block's position in its run is known from the task log.
#
# H2, block level, in four ROIs (the H2 cluster, which is circular for H2's size but not for
# whether that size depends on sequence; and three anatomical ROIs defined without the data):
#   1. Baseline H2 at block level: y ~ mode * content + (1 | participant).
#   2. + block position (1-4): does H2 survive position?
#   3. Carry-over: do neutral blocks that follow a suicidal block differ from neutral blocks
#      that open the run (the ratings test, repeated on the brain)?
#   4. H2 within each of the four starting points separately.
#   5. H2 by order group (analytic-first vs decentered-first) and by run number (time on task).
# H4, run level (connectivity_per_run.csv, registered pair / window / signal):
#   6. Mode effect with order group, run number, and which mode opened the run.
#
# Codes: mode +0.5 analytic / -0.5 decentered; content +0.5 suicidal / -0.5 neutral. The
# mode:content coefficient is therefore (analytic reactivity - decentered reactivity), the
# registered H2 direction, positive when the H2 effect is present.
#
# Reads : fsl_results/A/<sub>/<sub>_run-*.feat/stats/cope{5..8}.nii.gz, group/roi/*.nii.gz,
#         repo/Data/BehavioralProcessed.csv, group/connectivity/connectivity_per_run.csv
# Writes: group/order_carryover_imaging.txt
# =============================================================================

# Set Up ---------
## Load libraries ---------
packages <- c("data.table", "RNifti", "lme4", "lmerTest")
new_packages <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
if (length(new_packages)) install.packages(new_packages)
for (thispack in packages) {
  suppressPackageStartupMessages(library(thispack, character.only = TRUE, quietly = TRUE, verbose = FALSE))
}

ROOT <- Sys.getenv("MINDLOCK_ROOT", unset = "/media/normega/BigStore/Mindlock")
RES  <- file.path(ROOT, "fsl_results", "A")
ROI  <- file.path(ROOT, "group", "roi")
OUT  <- file.path(ROOT, "group", "order_carryover_imaging.txt")
CELL <- c(Sense_N = 5L, Sense_S = 6L, Judge_N = 7L, Judge_S = 8L)
ROIS <- c("H2 cluster (circular for size)"  = "h2_cluster.nii.gz",
          "Insula, anatomical"              = "ins_anat.nii.gz",
          "Supramarginal/angular, anat."    = "smg_ang_anat.nii.gz",
          "L sup. parietal/postcentral, anat." = "spl_postc_L_anat.nii.gz")
idx <- lapply(ROIS, function(f) which(as.vector(readNifti(file.path(ROI, f))) > 0.5))

## ---- block sequence from the task log ------------------------------------------------
B <- fread(file.path(ROOT, "repo", "Data", "BehavioralProcessed.csv"))
G <- B[trial_type == "Generation"][order(subid, session, run, onset)]
G[, pos := seq_len(.N), by = .(subid, session, run)]
G[, cell := paste(frame, content, sep = "_")]
G[, start := cell[pos == 1], by = .(subid, session, run)]
first_mode <- G[, .(first = frame[1]), by = subid]
G <- merge(G, first_mode, by = "subid")
G[, order_grp := ifelse(first == "Judge", "analytic-first", "decentered-first")]
# one imaging run per (subid, run); for the participant scanned twice, keep the session
# whose runs FEAT used (the run labels are unique within the imaging tree)
G <- G[, .SD[session == max(session)], by = .(subid, run)]

## ---- ROI means per block ---------------------------------------------------------------
subs <- sort(grep("^sub-", basename(list.dirs(RES, recursive = FALSE)), value = TRUE))
rows <- list()
for (s in subs) {
  feats <- Sys.glob(file.path(RES, s, paste0(s, "_run-*.feat")))
  for (fd in feats) {
    r <- sub("^.*_(run-\\d+)\\.feat$", "\\1", basename(fd))
    g <- G[subid == s & run == r]
    if (nrow(g) != 4) next
    for (cl in names(CELL)) {
      f <- file.path(fd, "stats", sprintf("cope%d.nii.gz", CELL[[cl]]))
      if (!file.exists(f)) next
      v <- as.vector(readNifti(f))
      gg <- g[cell == cl]
      rows[[length(rows) + 1]] <- data.table(
        subid = s, run = r, cell = cl, pos = gg$pos, start = gg$start, order_grp = gg$order_grp,
        roi = names(ROIS), y = vapply(idx, function(i) mean(v[i], na.rm = TRUE), 0))
    }
  }
}
D <- rbindlist(rows)
D[, `:=`(mode = ifelse(grepl("^Judge", cell), 0.5, -0.5),
         content = ifelse(grepl("_S$", cell), 0.5, -0.5),
         opens = as.integer(pos == 1),
         runnum = as.integer(sub("run-", "", run)))]

## ---- output helpers ---------------------------------------------------------------------
con <- file(OUT, "w")
wr <- function(...) { s <- sprintf(...); cat(s, file = con); cat(s) }
fp <- function(p) if (is.na(p)) "   NA" else if (p < .001) "<.001" else sprintf("%.3f", p)
term <- function(m, t) { cf <- coef(summary(m)); if (!t %in% rownames(cf)) return(c(NA, NA, NA))
  cf[t, c("Estimate", "Std. Error", "Pr(>|t|)")] }
row <- function(lbl, m, t) { x <- term(m, t)
  wr("    %-46s %+8.2f  (SE %5.2f)  p %s\n", lbl, x[1], x[2], fp(x[3])) }

wr("Block sequence and mode order: checks on the brain measures (H2, H4)\n")
wr("Generated by code/order_carryover_imaging.R, %s. Variant A.\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
wr("%d blocks in %d runs from %d participants; order groups: %s.\n",
   D[roi == names(ROIS)[1], .N], uniqueN(D[, paste(subid, run)]), uniqueN(D$subid),
   paste(D[roi == names(ROIS)[1], .(n = uniqueN(subid)), by = order_grp][, paste(n, order_grp)], collapse = ", "))
wr("Starting points (runs): %s\n",
   paste(unique(D[, .(subid, run, start)])[, .N, by = start][order(start)][, paste0(start, " ", N)], collapse = ", "))
wr("H2 term = mode:content = analytic reactivity - decentered reactivity (cope units; positive = registered direction).\n")

for (rn in names(ROIS)) {
  d <- D[roi == rn]
  wr("\n==================== %s ====================\n", rn)
  m0 <- lmer(y ~ mode * content + (1 | subid), data = d)
  m1 <- lmer(y ~ mode * content + factor(pos) + (1 | subid), data = d)
  wr("  1-2. H2 at block level, without and with block position\n")
  row("H2, no sequence terms", m0, "mode:content")
  row("H2, + block position (1-4)", m1, "mode:content")
  wr("    position terms jointly: %s\n", fp(anova(m1, lmer(y ~ mode * content + (1 | subid), data = d, REML = TRUE), refit = TRUE)$`Pr(>Chisq)`[2]))

  wr("  3. Carry-over into neutral blocks (opens the run vs follows a suicidal block)\n")
  n <- d[content < 0]
  m3 <- lmer(y ~ mode * opens + (1 | subid), data = n)
  mm <- n[, .(m = mean(y), k = .N), by = .(mode = ifelse(mode > 0, "analytic", "decentered"), opens)][order(mode, opens)]
  for (i in seq_len(nrow(mm)))
    wr("    %-10s neutral, %-26s mean %+7.2f  (%d blocks)\n", mm$mode[i],
       ifelse(mm$opens[i] == 1, "opening the run", "after a suicidal block"), mm$m[i], mm$k[i])
  row("opens the run (vs after a suicidal block)", m3, "opens")
  row("  x mode", m3, "mode:opens")

  wr("  4. H2 within each starting point\n")
  for (st in sort(unique(d$start))) {
    ds <- d[start == st]
    ms <- lmer(y ~ mode * content + (1 | subid), data = ds)
    x <- term(ms, "mode:content")
    wr("    start %-8s (%3d runs)  H2 %+8.2f  (SE %5.2f)  p %s\n", st,
       uniqueN(ds[, paste(subid, run)]), x[1], x[2], fp(x[3]))
  }
  m4 <- lmer(y ~ mode * content * factor(start) + (1 | subid), data = d)
  m4r <- lmer(y ~ mode * content + mode * factor(start) + content * factor(start) + (1 | subid), data = d)
  wr("    H2 x starting point (3 df): %s\n", fp(anova(m4, m4r, refit = TRUE)$`Pr(>Chisq)`[2]))

  wr("  5. H2 by order group and by run number\n")
  for (grp in c("analytic-first", "decentered-first")) {
    mo <- lmer(y ~ mode * content + (1 | subid), data = d[order_grp == grp])
    x <- term(mo, "mode:content")
    wr("    %-17s (n = %2d)  H2 %+8.2f  (SE %5.2f)  p %s\n", grp,
       uniqueN(d[order_grp == grp]$subid), x[1], x[2], fp(x[3]))
  }
  d[, og := ifelse(order_grp == "analytic-first", 0.5, -0.5)]
  m5 <- lmer(y ~ mode * content * og + (1 | subid), data = d)
  row("H2 x order group", m5, "mode:content:og")
  d[, rc := runnum - mean(runnum)]
  m6 <- lmer(y ~ mode * content * rc + (1 | subid), data = d)
  row("H2 x run number (per run)", m6, "mode:content:rc")
}

## ---- H4: coupling and sequence -------------------------------------------------------------
wr("\n==================== H4: DMN_pfc-ECN_pfc coupling, per run ====================\n")
C <- fread(file.path(ROOT, "group", "connectivity", "connectivity_per_run.csv"))
C <- C[hypothesis == "H4" & window == "maint" & signal == "med" & content == "all"]
runinfo <- unique(G[, .(subid, run, start, order_grp)])
C <- merge(C, runinfo, by.x = c("subject", "run"), by.y = c("subid", "run"))
C[, `:=`(dec = ifelse(mode == "Decentered", 0.5, -0.5),
         og = ifelse(order_grp == "analytic-first", 0.5, -0.5),
         rc = as.integer(sub("run-", "", run)),
         dec_opens = as.integer((mode == "Decentered") == grepl("^Sense", start)))]
C[, rc := rc - mean(rc)]
wr("%d run x mode estimates from %d participants.\n", nrow(C), uniqueN(C$subject))
h0 <- lmer(z ~ dec + (1 | subject), data = C)
h1 <- lmer(z ~ dec * og + (1 | subject), data = C)
h2 <- lmer(z ~ dec * rc + (1 | subject), data = C)
h3 <- lmer(z ~ dec + dec_opens + (1 | subject), data = C)
row("mode effect (decentered - analytic), per run", h0, "dec")
row("mode effect, adjusted for order group", h1, "dec")
row("  mode x order group", h1, "dec:og")
row("mode effect, adjusted for run number", h2, "dec")
row("  mode x run number", h2, "dec:rc")
row("mode effect, adjusted for opening the run", h3, "dec")
row("  the mode that opened the run", h3, "dec_opens")
for (grp in c("analytic-first", "decentered-first")) {   # not `og`: that is a column of C
  mo <- lmer(z ~ dec + (1 | subject), data = C[order_grp == grp])
  x <- term(mo, "dec")
  wr("    %-17s (n = %2d)  mode effect %+.3f  (SE %.3f)  p %s\n", grp,
     uniqueN(C[order_grp == grp]$subject), x[1], x[2], fp(x[3]))
}
close(con)
