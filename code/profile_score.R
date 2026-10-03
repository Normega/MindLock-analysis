#!/usr/bin/env Rscript
# =============================================================================
# profile_score.R — the pre-registered composite risk score (profileScore),
# ported from ScaleAnalysis.R so it is reproducible inside this repository.
#
#   SCALEDATA=/path/to/ScaleData Rscript code/profile_score.R
#
# PROVENANCE. profileScore arrived in repo/Data/scalesWithComposite.csv as a
# precomputed column with no definition anywhere in this repository. It is defined by
# ScaleAnalysis.R, which lives on the shared drive
# (I:/Shared drives/MindLock/Analysis/ScaleAnalysis.R) and reads two files that are NOT
# in this repository:
#     <ScaleData>/baseline_combined.xlsx   item-level baseline questionnaires
#     <ScaleData>/24hour.xlsx              24-hour follow-up affect rating
# Point SCALEDATA at a directory containing both. Without them this cannot run, and the
# script says so rather than silently producing a different score.
#
# ============================ READ THIS BEFORE USING IT ======================
# profileScore is the FIRST PRINCIPAL COMPONENT of ten variables, and three of them are
# outcome measures from this study rather than baseline traits:
#
#   baseline / history                        from THIS study
#     IFES              dispositional           VividnessReactivity  imgrating  S - N
#     SUIS              daily imagery use       AffectReactivity     afrating   S - N
#     tafs_selfsuicidal                         followReactivity     24-h follow-up
#     tafs_uncontrolSelf
#     selfharm          STS item 2, past-week urge to self-harm (0-4)
#     Beck_worst_16     suicide preparation
#     how_many_depEP    past depressive episodes (winsorised, see below)
#
# That composition is pre-registered and defensible AS A RISK PROFILE. It is NOT
# defensible to then correlate profileScore with in-scanner distress or vividness
# reactivity and report the result as an association between reactivity and suicide
# risk: the outcome is one of the predictor's own inputs. That is part-whole
# circularity, and it inflates the correlation badly.
#
# Measured, on n = 53:
#   profileScore ~ the 15 questionnaire scales             R2 = 0.774
#   + in-scanner distress and vividness reactivity         R2 = 0.939
#   partial r with profileScore, controlling all 15 scales: distress +0.574, vividness
#                                                           +0.609 (both p < .0001)
#
# So the reported r = +0.589 (distress) and +0.466 (vividness) against profileScore are
# NOT independent clinical associations. For a non-circular estimate, use the baseline
# constituents directly -- see code/composite_risk_stress_test.R, where the trait
# measures give +0.25 to +0.29 and IFES and SUIS give essentially zero.
#
# TRAIT_ONLY=1 recomputes the PCA over the seven baseline variables alone, which is the
# version that may legitimately be correlated with this study's outcomes. Doing so shows
# exactly what the circularity was worth (n = 53):
#
#                        vs distress reactivity   vs vividness reactivity
#   full composite            r = +0.588               r = +0.466
#   trait-only composite      r = +0.267 (p = .054)    r = +0.186 (p = .183)
#
# Removing this study's own outcomes from the predictor more than halves the distress
# association and leaves it marginal; the vividness one does not survive at all.
#
# VERIFIED 2026-08-16. This port reproduces the distributed profileScore column in
# repo/Data/scalesWithComposite.csv: |r| = 0.999989 across the 40 participants with
# complete data, 0.999778 across all 73. The residual is psych::pca(missing = TRUE)
# imputing differently under psych 2.6.5 than under the version used in 2025, and it is
# almost entirely one participant (sub-014) who is missing 4 of the 10 inputs. Excluding
# that participant alone gives |r| = 0.999973. The port is the definition; the CSV is a
# 2025 rendering of it.
# =============================================================================
ROOT   <- Sys.getenv("MINDLOCK_ROOT", unset = "/media/normega/BigStore/Mindlock")
SCALED <- Sys.getenv("SCALEDATA", unset = "")
TRAIT_ONLY <- nzchar(Sys.getenv("TRAIT_ONLY", unset = ""))
BEH    <- file.path(ROOT, "repo", "Data", "BehavioralProcessed.csv")

# Checked BEFORE the library() calls: the missing input is the useful error, and it
# should not be masked by a missing-package error on a machine that has the data.
if (!nzchar(SCALED) || !file.exists(file.path(SCALED, "baseline_combined.xlsx")))
  stop("set SCALEDATA to a directory holding baseline_combined.xlsx and 24hour.xlsx\n",
       "  (shared drive: I:/Shared drives/MindLock/Data/ScaleData/). These are ",
       "controlled-access\n  and are deliberately not in this repository.")

suppressPackageStartupMessages({ library(psych); library(readxl); library(dplyr); library(tidyr); library(data.table) })

## ---- scoring keys, verbatim from ScaleAnalysis.R -------------------------------
scaleData <- read_excel(file.path(SCALED, "baseline_combined.xlsx"))
keys <- list(
  PHQ                = paste0("PHQ_", 1:9),
  ffmq_total         = c("FFMQ_1","FFMQ_6","FFMQ_11","FFMQ_2","-FFMQ_7","FFMQ_12",
                         "-FFMQ_3","-FFMQ_8","-FFMQ_13","-FFMQ_4","-FFMQ_9","-FFMQ_14",
                         "FFMQ_5","FFMQ_10","FFMQ_15"),
  tafs_poscontrol    = paste0("TAFS_", 1:3),
  tafs_selfsuicidal  = paste0("TAFS_", 13:15),
  tafs_uncontrolSelf = c("TAFS_7","TAFS_9","TAFS_11","TAFS_12"),
  tafs_uncontrolOther= c("TAFS_16","TAFS_17","TAFS_18","TAFS_22","TAFS_26","TAFS_27",
                         "TAFS_28","TAFS_29","TAFS_30"),
  RRS_brooding       = c("RRS_5","RRS_10","RRS_13","RRS_15","RRS_16"),
  RRS_reflection     = c("RRS_7","RRS_11","RRS_12","RRS_20","RRS_21"),
  WBSI               = paste0("WBSI_", 1:15),
  IFES               = paste0("ifes_", 1:24),
  CSS                = paste0("CSS_", 1:5),
  ReSSI_Perspective  = "image_perspective",
  SUIS               = paste0("SUIS_", 1:12),
  BeckWorst          = paste0("Beck_worst_", 1:19),
  PHQ_Difficulty     = "PHQ_difficulty")
my.scales <- scoreItems(make.keys(scaleData, keys), scaleData, totals = TRUE)
my.scores <- data.frame(my.scales$scores)

## ---- the seven baseline constituents --------------------------------------------
prof <- data.frame(
  subid                   = scaleData$study_ID,
  DispositionalReactivity = my.scores$IFES,
  DailyImagery            = my.scores$SUIS,
  TAFselfsui              = my.scores$tafs_selfsuicidal,
  TAFuncontrolself        = my.scores$tafs_uncontrolSelf,
  SelfHarmUrge            = scaleData$selfharm,
  SuicidePrep             = scaleData$Beck_worst_16,
  DepEps                  = scaleData$how_many_depEP)

## DepEps: 40 and 99 are not counts. They are what participants entered when episodes
## could not be individuated ("a lot", no clear boundary between one and the next) --
## confirmed by the study team, 2026-08-31. They are therefore high values, not missing values,
## and the pre-2026 rule of setting them to NA discarded 10 of the 50 non-missing
## answers AND, because those ten are the most-episodic participants, discarded them
## non-randomly. Winsorise to the highest countable answer in the sample instead.
## DEPEPS_RULE=drop restores the old rule for sensitivity checks.
depeps_cap <- max(prof$DepEps[is.finite(prof$DepEps) & prof$DepEps < 40])
n_uncountable <- sum(prof$DepEps >= 40, na.rm = TRUE)
if (identical(Sys.getenv("DEPEPS_RULE"), "drop")) {
  prof$DepEps[prof$DepEps >= 40] <- NA
  cat(sprintf("DepEps: LEGACY rule, %d uncountable answers set to NA\n", n_uncountable))
} else {
  prof$DepEps[prof$DepEps >= 40] <- depeps_cap
  cat(sprintf("DepEps: %d uncountable answers (40/99) winsorised to %g\n",
              n_uncountable, depeps_cap))
}

## ---- the three study-derived constituents ----------------------------------------
if (!TRAIT_ONLY) {
  d <- fread(BEH)
  react <- function(tt, col) {
    x <- d[trial_type == tt, .(v = mean(get(col), na.rm = TRUE)), by = .(subid, content)]
    w <- dcast(x, subid ~ content, value.var = "v")
    data.table(subid = as.numeric(sub("sub-", "", w$subid)), r = w$S - w$N)
  }
  viv <- react("ImgRating", "imgrating"); setnames(viv, "r", "VividnessReactivity")
  aff <- react("AffRating", "afrating");  setnames(aff, "r", "AffectReactivity")
  fu  <- as.data.table(read_excel(file.path(SCALED, "24hour.xlsx")))[
           , .(subid = study_ID, followReactivity = affect_unngaa_bildet)]
  prof <- prof |> left_join(viv, by = "subid") |> left_join(aff, by = "subid") |>
                  left_join(fu,  by = "subid")
}

ids <- prof$subid
pc  <- pca(prof[, setdiff(names(prof), "subid")], scores = TRUE, missing = TRUE)
out <- data.frame(subid = ids, profileScore = as.numeric(pc$scores))
cat(sprintf("profileScore: PC1 of %d variables%s, n = %d, proportion variance = %.3f\n",
            ncol(prof) - 1, if (TRAIT_ONLY) " (TRAIT-ONLY, non-circular)" else
            " (INCLUDES this study's reactivity outcomes -- see header)",
            sum(!is.na(out$profileScore)), pc$Vaccounted[2, 1]))
f <- file.path(ROOT, "group",
               if (TRAIT_ONLY) "profileScore_traitonly.csv" else "profileScore.csv")
fwrite(out, f); cat("wrote", f, "\n")
