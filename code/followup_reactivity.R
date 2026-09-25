#!/usr/bin/env Rscript
# =============================================================================
# followup_reactivity.R — the 24-hour follow-up as a result in its own right.
#
#   Rscript code/followup_reactivity.R
#
# One day after the scan, participants rated three items on 0-100 visual analogue
# scales (ScaleData/24hour.xlsx):
#
#   affect_glede          "glede"            positive affect
#   affect_haaploes       "håpløs"           hopelessness
#   affect_unngaa_bildet  "unngå bildet"     urge to AVOID the image   <- the reactivity item
#
# The third is the follow-up reactivity measure: how much the participant still wanted to
# push the suicidal image away a day later. It is the only one of the three that is
# specifically about the imagery, and it is the one that feeds the pre-registered
# composite. Until now it entered the analysis ONLY as a hidden input to profileScore and
# was never reported on its own, which is why this script exists.
#
# ---------------------------------------------------------------------------
# CIRCULARITY, and the rule that follows from it (decision F2).
#
# profileScore is PC1 of ten variables, and affect_unngaa_bildet is one of them, alongside
# in-scanner vividness and affect reactivity. Correlating the registered composite with
# the follow-up rating therefore correlates a predictor with one of its own inputs. Under
# the agreed rule, the PRIMARY estimate against any reactivity measure -- in-scanner or
# follow-up -- is the seven-variable TRAIT-ONLY composite. The registered composite is
# printed beside it, flagged CIRCULAR, so the size of the inflation is visible rather
# than hidden. Neither is dropped; only one of them is quotable.
#
# The in-scanner reactivity correlations below are NOT circular in either direction:
# they relate two separately measured outcomes to each other.
# ---------------------------------------------------------------------------
#
# SAMPLE. Restricted to the analysed imaging sample (group/A/H1_SuiVsNeu/design.keep),
# because that is the sample every other result describes. 48 of the 56 have a follow-up
# record; the eight without one are non-response at 24 hours, not exclusions.
#
# MULTIPLICITY. 3 follow-up items x 4 covariates = 12 tests, exploratory,
# Benjamini-Hochberg across the block. The pre-specified test of interest is
# affect_unngaa_bildet against the trait-only composite; the other 11 are context.
#
# PRIVACY. 24hour.xlsx carries free-text comment fields and is controlled-access. This
# script reads it and writes AGGREGATE STATISTICS ONLY -- n, mean, SD, range, r, p. No
# participant-level value and no free text is written to the output.
#
# Writes: group/followup_reactivity.txt
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(readxl) })

ROOT   <- Sys.getenv("MINDLOCK_ROOT", unset = "/media/normega/BigStore/Mindlock")
SCALED <- Sys.getenv("SCALEDATA", unset = file.path(ROOT, "ScaleData"))
FU     <- file.path(SCALED, "24hour.xlsx")
BEH    <- file.path(ROOT, "repo", "Data", "BehavioralProcessed.csv")
KEEPF  <- file.path(ROOT, "group", "A", "H1_SuiVsNeu", "design.keep")
OUT    <- file.path(ROOT, "group", "followup_reactivity.txt")
if (!file.exists(FU))
  stop("set SCALEDATA to the directory holding 24hour.xlsx (controlled-access, not in this repo)")
stopifnot(file.exists(BEH), file.exists(KEEPF))

key  <- function(x) sprintf("sub-%03d", as.integer(gsub("\\D", "", as.character(x))))
keep <- readLines(KEEPF)

ITEMS <- c(affect_unngaa_bildet = "urge to avoid the image",
           affect_haaploes      = "hopelessness",
           affect_glede         = "positive affect")

F24 <- as.data.table(read_excel(FU))[, c("study_ID", names(ITEMS)), with = FALSE]
F24[, sid := key(study_ID)]
for (v in names(ITEMS)) F24[[v]] <- suppressWarnings(as.numeric(F24[[v]]))
F24 <- F24[sid %in% keep]

# ---- in-scanner reactivity, defined exactly as in rating_covariate_matrix.R ----
B <- fread(BEH)[trial_type == "FullBlock" & !is.na(imgrating) & !is.na(afrating)]
B[, cell := paste0(ifelse(frame == "Sense", "Dec", "Anal"), "_", content)]
W <- dcast(B, subid + run ~ cell, value.var = c("imgrating", "afrating"))
need <- c(outer(c("imgrating", "afrating"), c("Anal_N","Anal_S","Dec_N","Dec_S"), paste, sep = "_"))
W <- W[complete.cases(W[, ..need])]
cont <- function(p) (W[[paste0(p,"_Dec_S")]] + W[[paste0(p,"_Anal_S")]]) / 2 -
                    (W[[paste0(p,"_Dec_N")]] + W[[paste0(p,"_Anal_N")]]) / 2
W[, distress_content  := cont("afrating")]
W[, vividness_content := cont("imgrating")]
P <- W[, .(distress_content = mean(distress_content),
           vividness_content = mean(vividness_content)), by = subid]
P[, sid := key(subid)]

# ---- composites ---------------------------------------------------------------
gettbl <- function(f, nm) {
  if (!file.exists(f)) return(NULL)
  T <- fread(f); T[, sid := key(subid)]; setnames(T, "profileScore", nm); T[, .(sid, get(nm))]
}
CMP <- fread(file.path(ROOT, "group", "profileScore_traitonly.csv"))[, .(sid = key(subid), profileScore_trait = profileScore)]
REG <- fread(file.path(ROOT, "group", "profileScore.csv"))[, .(sid = key(subid), profileScore = profileScore)]

M <- Reduce(function(a, b) merge(a, b, by = "sid", all.x = TRUE),
            list(F24[, c("sid", names(ITEMS)), with = FALSE],
                 P[, .(sid, distress_content, vividness_content)], CMP, REG))

COVS <- c(profileScore_trait = "trait-only composite (7 baseline vars)",
          profileScore       = "registered composite (10 vars)",
          distress_content   = "in-scanner distress reactivity (S-N)",
          vividness_content  = "in-scanner vividness reactivity (S-N)")

res <- rbindlist(lapply(names(ITEMS), function(it) rbindlist(lapply(names(COVS), function(cv) {
  x <- M[[it]]; y <- M[[cv]]; ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 10) return(NULL)
  ct <- cor.test(x[ok], y[ok])
  data.table(item = it, covariate = cv, n = sum(ok), r = unname(ct$estimate),
             lo = ct$conf.int[1], hi = ct$conf.int[2], p = ct$p.value,
             circular = cv == "profileScore")
}))))
res[, p_fdr := p.adjust(p, "BH")]

con <- file(OUT, "w"); wr <- function(...) { cat(sprintf(...), file = con); cat(sprintf(...)) }
wr("24-hour follow-up ratings and their correlates\n")
wr("Generated by code/followup_reactivity.R. Aggregate statistics only; 24hour.xlsx is\n")
wr("controlled-access and carries free text, none of which is reproduced here.\n")
wr("Generated: %s\n\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
wr("Sample: the analysed imaging cohort (N = %d); %d have a 24-hour record.\n", length(keep), nrow(F24))
wr("The %d without one are non-response at follow-up, not exclusions.\n\n", length(keep) - nrow(F24))

wr("=== 1. DESCRIPTIVES (0-100 visual analogue scales) ===\n")
wr("%-24s %-26s %5s %8s %8s %6s %6s\n", "item", "meaning", "n", "mean", "SD", "min", "max")
for (v in names(ITEMS)) {
  x <- M[[v]][is.finite(M[[v]])]
  wr("%-24s %-26s %5d %8.1f %8.1f %6.0f %6.0f\n", v, ITEMS[[v]], length(x), mean(x), sd(x), min(x), max(x))
}

wr("\n=== 2. CORRELATIONS (%d tests, BH-adjusted across the block) ===\n", nrow(res))
wr("The pre-specified test is 'urge to avoid the image' x trait-only composite.\n")
wr("CIRC marks a cell where the follow-up rating is one of the composite's own ten\n")
wr("inputs; those values are inflated by construction and must not be quoted as a\n")
wr("clinical association. Report the trait-only row instead.\n\n")
wr("%-24s %-20s %4s %8s %-18s %9s %9s %s\n",
   "item", "covariate", "n", "r", "95% CI", "p", "p_FDR", "")
for (i in order(res$item != "affect_unngaa_bildet", res$p)) {
  wr("%-24s %-20s %4d %+8.3f [%+.3f,%+.3f] %9.4f %9.3f %s\n",
     res$item[i], res$covariate[i], res$n[i], res$r[i], res$lo[i], res$hi[i],
     res$p[i], res$p_fdr[i], if (res$circular[i]) "CIRC" else "")
}

wr("\n=== 3. WHAT THIS SHOWS ===\n")
g <- function(it, cv) res[item == it & covariate == cv]
a <- g("affect_unngaa_bildet", "profileScore_trait"); b <- g("affect_unngaa_bildet", "profileScore")
wr("Follow-up avoidance x composite: trait-only r = %+.3f (p = %.3f), registered\n", a$r, a$p)
wr("r = %+.3f (p = %.4f). The gap between the two is the part-whole circularity,\n", b$r, b$p)
wr("not a clinical effect: the follow-up rating is an input to the registered score.\n")
d <- g("affect_unngaa_bildet", "distress_content"); v <- g("affect_unngaa_bildet", "vividness_content")
wr("Follow-up avoidance x in-scanner reactivity: distress r = %+.3f (p = %.3f),\n", d$r, d$p)
wr("vividness r = %+.3f (p = %.3f), n = %d. Neither is circular.\n", v$r, v$p, d$n)
close(con)
cat("\nwrote", OUT, "\n")
