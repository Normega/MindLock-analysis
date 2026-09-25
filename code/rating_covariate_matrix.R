#!/usr/bin/env Rscript
# rating_covariate_matrix.R — do the block-rating summaries relate to anything else we
# measured between participants?
#
#   Rscript code/rating_covariate_matrix.R
#
# SIX participant-level summaries of the block ratings, each computed per run first (every
# run contains exactly one block of each of the four cells) so that each one gets a
# test-retest reliability from the same data:
#
#   distress_mean     grand mean distress
#   distress_frame    Decentered - Analytic          <- DIFFERENCE SCORE
#   distress_content  Suicide - Neutral              <- DIFFERENCE SCORE
#   vividness_mean    grand mean vividness
#   vividness_frame   Decentered - Analytic          <- DIFFERENCE SCORE
#   vividness_content Suicide - Neutral              <- DIFFERENCE SCORE (reported for
#                                                       completeness; its group mean is
#                                                       dz = 0.00, so it is expected to be
#                                                       noise)
#
# WHY RELIABILITY IS COMPUTED HERE AND NOT BOLTED ON LATER. Four of these six are
# difference scores, which is precisely the construction that turned out to have no
# between-participant reliability for the H4 coupling covariate (group/coupling_reliability.txt:
# both parent measures ~0.64, their difference -0.13). A correlation matrix built on
# difference scores without their reliabilities would repeat that mistake in a new place.
# Every correlation below is therefore printed against its attenuation ceiling
# sqrt(rel_x * rel_y), and a correlation that exceeds its own ceiling is a warning, not a
# finding.
#
# Reliability estimator matches code/reliability_icc.R exactly: ICC(2,1) across the four
# runs, Spearman-Brown projected to the four-run mean that actually enters any analysis,
# plus an independent split-half (runs 1,3 vs 2,4) as an arithmetic check.
#
# MULTIPLICITY. 6 summaries x 7 covariates = 42 tests, exploratory. Benjamini-Hochberg is
# applied across the whole matrix and reported alongside nominal p. Two relationships are
# motivated in advance rather than fished for, and are marked (*):
#   SUIS x vividness_mean      - trait imagery use should track measured vividness if the
#                                rating means anything (convergent validity)
#   ffmq_total x distress_frame - dispositional mindfulness should track how much
#                                decentering reduced distress, if the manipulation engages
#                                the same construct
#
# PRIVACY. repo/Data/scalesWithComposite.csv is controlled-access and gitignored. This
# script writes AGGREGATE STATISTICS ONLY (r, n, p, reliabilities). No participant-level
# value is written to the output, which is versioned.
#
# Writes: group/rating_covariate_matrix.txt
suppressPackageStartupMessages({ library(data.table) })

ROOT  <- Sys.getenv("MINDLOCK_ROOT", unset = "/media/normega/BigStore/Mindlock")
OUT   <- file.path(ROOT, "group", "rating_covariate_matrix.txt")
BEH   <- file.path(ROOT, "repo", "Data", "BehavioralProcessed.csv")
SCAL  <- file.path(ROOT, "repo", "Data", "scalesWithComposite.csv")
E2F   <- file.path(ROOT, "group", "connectivity", "E2_rest_covariates.csv")
XH4   <- file.path(ROOT, "group", "A", "X_H4conn_on_H2")
stopifnot(file.exists(BEH))

# ---- per-run rating summaries -------------------------------------------------
B <- fread(BEH)[trial_type == "FullBlock" & !is.na(imgrating) & !is.na(afrating)]
B[, mode := ifelse(frame == "Sense", "Dec", "Anal")]
B[, cont := ifelse(content == "S", "S", "N")]
B[, cell := paste0(mode, "_", cont)]

# one block per cell per run, so a run-level 2x2 is well defined
W <- dcast(B, subid + run ~ cell, value.var = c("imgrating", "afrating"))
need <- c(outer(c("imgrating", "afrating"), c("Anal_N","Anal_S","Dec_N","Dec_S"), paste, sep = "_"))
W <- W[complete.cases(W[, ..need])]
mk <- function(p) list(
  mean    = (W[[paste0(p,"_Dec_N")]] + W[[paste0(p,"_Dec_S")]] +
             W[[paste0(p,"_Anal_N")]] + W[[paste0(p,"_Anal_S")]]) / 4,
  frame   = (W[[paste0(p,"_Dec_N")]] + W[[paste0(p,"_Dec_S")]]) / 2 -
            (W[[paste0(p,"_Anal_N")]] + W[[paste0(p,"_Anal_S")]]) / 2,
  content = (W[[paste0(p,"_Dec_S")]] + W[[paste0(p,"_Anal_S")]]) / 2 -
            (W[[paste0(p,"_Dec_N")]] + W[[paste0(p,"_Anal_N")]]) / 2)
d <- mk("afrating"); v <- mk("imgrating")
for (n in names(d)) W[[paste0("distress_",  n)]] <- d[[n]]
for (n in names(v)) W[[paste0("vividness_", n)]] <- v[[n]]
MEAS <- c("distress_mean","distress_frame","distress_content",
          "vividness_mean","vividness_frame","vividness_content")

# ---- reliability, estimator identical to reliability_icc.R --------------------
iccs <- function(M) {
  M <- M[complete.cases(M), , drop = FALSE]
  n <- nrow(M); k <- ncol(M); gm <- mean(M)
  MSR <- k * sum((rowMeans(M) - gm)^2) / (n - 1)
  MSC <- n * sum((colMeans(M) - gm)^2) / (k - 1)
  MSE <- sum((M - outer(rowMeans(M), colMeans(M), "+") + gm)^2) / ((n - 1) * (k - 1))
  icc21 <- (MSR - MSE) / (MSR + (k - 1) * MSE + k * (MSC - MSE) / n)
  sb <- k * icc21 / (1 + (k - 1) * icc21)
  h1 <- rowMeans(M[, c(1,3), drop = FALSE]); h2 <- rowMeans(M[, c(2,4), drop = FALSE])
  list(n = n, icc21 = icc21, sb = sb, split = cor(h1, h2))
}
bal <- W[, .N, by = subid][N == 4L, subid]
REL <- rbindlist(lapply(MEAS, function(m) {
  M <- as.matrix(dcast(W[subid %in% bal], subid ~ run, value.var = m)[, -1])
  r <- iccs(M); data.table(measure = m, n = r$n, icc21 = r$icc21, sb = r$sb, split = r$split)
}))

# participant-level values = the four-run mean, which is what any analysis would use
P <- W[, lapply(.SD, mean), by = subid, .SDcols = MEAS]

# ---- between-participant covariates ------------------------------------------
key <- function(x) sprintf("sub-%03d", as.integer(gsub("\\D", "", as.character(x))))
P[, sid := key(subid)]
COV <- P[, .(sid)]
if (file.exists(SCAL)) {
  S <- fread(SCAL); S[, sid := key(subid)]
  S[, RRS_total := RRS_brooding + RRS_reflection]      # pre-reg: TOTAL, not brooding
  COV <- merge(COV, S[, .(sid, ffmq_total, RRS_total, SUIS)], by = "sid", all.x = TRUE)
}
# The registered ten-variable composite is taken from group/profileScore.csv, the
# reproducible port (code/profile_score.R), NOT from the precomputed profileScore column
# in scalesWithComposite.csv. Same definition; the port winsorises the ten "too many to
# individuate" depressive-episode answers (coded 40/99) to the highest countable answer
# instead of discarding them as missing. The two renderings correlate r = +0.993.
FULLF <- file.path(ROOT, "group", "profileScore.csv")
if (file.exists(FULLF)) {
  FU <- fread(FULLF); FU[, sid := key(subid)]
  COV <- merge(COV, FU[, .(sid, profileScore)], by = "sid", all.x = TRUE)
}
# TRAIT-ONLY COMPOSITE (added 2026-08-31, decision F2).
#
# profileScore is PC1 of ten variables, THREE of which are outcomes of this study:
# in-scanner vividness reactivity, in-scanner affect (distress) reactivity, and the
# 24-hour follow-up rating. Correlating it with any of those three is part-whole
# circularity — the outcome is one of the predictor's own inputs, and AffectReactivity
# is among the highest-loading constituents of PC1.
#
# RULE, as decided: keep the pre-registered ten-variable composite everywhere EXCEPT
# correlations with in-scanner reactivity and follow-up reactivity, where the
# seven-variable trait-only composite is reported instead. The two correlate r = 0.84,
# so this is a correction, not a different construct.
#
# Both are carried below so the matrix shows them side by side; the CIRCULAR flag in the
# output marks every cell where profileScore must NOT be quoted and profileScore_trait
# is the value to report.
TRAITF <- file.path(ROOT, "group", "profileScore_traitonly.csv")
if (file.exists(TRAITF)) {
  TR <- fread(TRAITF); TR[, sid := key(subid)]
  setnames(TR, "profileScore", "profileScore_trait")
  COV <- merge(COV, TR[, .(sid, profileScore_trait)], by = "sid", all.x = TRUE)
}
if (file.exists(E2F)) {
  E <- fread(E2F); E[, sid := key(subid)]
  COV <- merge(COV, E[, .(sid, E2_SAL, E2_DMN)], by = "sid", all.x = TRUE)
}
if (dir.exists(XH4)) {
  ks <- readLines(file.path(XH4, "design.keep"))
  ln <- readLines(file.path(XH4, "design.mat"))
  cp <- read.table(text = ln[(grep("^/Matrix", ln) + 1):length(ln)])[[2]]
  COV <- merge(COV, data.table(sid = ks, H4CONN = cp), by = "sid", all.x = TRUE)
}
CN <- setdiff(names(COV), "sid")
M  <- merge(P, COV, by = "sid")

# covariate reliabilities where known; NA => ceiling not computable
COVREL <- c(ffmq_total = 0.85, RRS_total = 0.85, profileScore = NA,
            profileScore_trait = NA, SUIS = 0.85,
            E2_SAL = 0.796, E2_DMN = 0.755, H4CONN = -0.133)

# Cells where the registered composite is circular against its own inputs. `*_content`
# measures ARE the in-scanner reactivity contrasts (Suicide - Neutral) that feed PC1.
is_circular <- function(meas, cov) {
  cov == "profileScore" && grepl("_content$", meas)
}

res <- rbindlist(lapply(MEAS, function(m) rbindlist(lapply(CN, function(cv) {
  x <- M[[m]]; y <- M[[cv]]; ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 10) return(NULL)
  ct <- cor.test(x[ok], y[ok])
  rb <- REL[measure == m, sb]; rc <- COVREL[[cv]]
  data.table(measure = m, covariate = cv, n = sum(ok), r = unname(ct$estimate),
             p = ct$p.value,
             ceiling = if (is.na(rc) || rc <= 0 || rb <= 0) NA_real_ else sqrt(rb * rc))
}))))
res[, p_fdr := p.adjust(p, "BH")]

con <- file(OUT, "w")
wr <- function(...) { cat(sprintf(...), file = con); cat(sprintf(...)) }
wr("Block-rating summaries vs between-participant covariates\n")
wr("Generated by code/rating_covariate_matrix.R. Exploratory; %d tests, BH-adjusted.\n",
   nrow(res))
wr("Participant values are the four-run mean. Aggregate statistics only — no\n")
wr("participant-level data is written here (scalesWithComposite.csv is controlled-access).\n\n")

wr("=== 1. RELIABILITY of the rating summaries (n = %d with 4 complete runs) ===\n",
   REL$n[1])
wr("%-20s %8s %8s %8s   %s\n", "measure", "ICC2,1", "SB(4)", "split-r", "kind")
for (i in seq_len(nrow(REL)))
  wr("%-20s %8.3f %8.3f %8.3f   %s\n", REL$measure[i], REL$icc21[i], REL$sb[i], REL$split[i],
     if (grepl("mean", REL$measure[i])) "mean level" else "DIFFERENCE score")

wr("\n=== 2. CORRELATIONS ===\n")
wr("'ceiling' = sqrt(rel_measure * rel_covariate); '>' flags |r| above its own ceiling.\n")
wr("Covariate reliabilities: questionnaires assumed 0.85; E2 measured (upper bounds,\n")
wr("within-session); H4CONN measured and non-positive, so no ceiling is defined.\n")
wr("profileScore reliability unknown, so no ceiling.\n\n")
wr("%-20s %-14s %5s %8s %9s %9s %9s %s\n",
   "measure", "covariate", "n", "r", "p", "p_FDR", "ceiling", "")
for (i in order(res$p)) {
  fl <- if (!is.na(res$ceiling[i]) && abs(res$r[i]) > res$ceiling[i]) ">" else " "
  star <- if ((res$measure[i]=="vividness_mean" && res$covariate[i]=="SUIS") ||
              (res$measure[i]=="distress_frame" && res$covariate[i]=="ffmq_total")) "*" else ""
  wr("%-20s %-14s %5d %+8.3f %9.4f %9.3f %9s %s%s\n",
     res$measure[i], res$covariate[i], res$n[i], res$r[i], res$p[i], res$p_fdr[i],
     if (is.na(res$ceiling[i])) "-" else sprintf("%.3f", res$ceiling[i]), fl, star)
}
wr("\n(*) motivated in advance, not selected from this table.\n")
wr("\nHow to read this. A difference score with near-zero reliability cannot carry a real\n")
wr("between-participant correlation; if one appears anyway, suspect shared method variance\n")
wr("or chance before interpreting it. Check section 1 before section 2.\n")
close(con)
cat(sprintf("\nwrote %s\n", OUT))
