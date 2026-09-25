#!/usr/bin/env Rscript
# =============================================================================
# composite_risk_stress_test.R — stress-test the distress-reactivity x composite-risk
# correlation, the study's strongest between-participant clinical result.
#
#   Rscript code/composite_risk_stress_test.R
#
# WHY. rating_covariate_matrix.R reports distress_content x profileScore r = +0.589
# (n = 53, p_FDR < .001) and vividness_content x profileScore r = +0.466 (p_FDR = .009).
# If that leads a clinical paper it has to survive scrutiny the exploratory matrix did
# not apply. Three specific gaps:
#
#  1. NO ATTENUATION CEILING. Every other correlation in that matrix is printed against
#     sqrt(rel_x * rel_y). profileScore is exempt, with the note "reliability unknown".
#     In a paper whose central methodological claim is that correlations must be read
#     against their measures' reliability, the flagship correlation being the one without
#     a ceiling is the first thing a reader will notice. This estimates one.
#
#  2. NO DEPRESSION CONTROL. Distress reactivity to suicidal imagery could track suicide
#     risk simply because both track depression severity. PHQ is available and was never
#     entered.
#
#  3. UNDOCUMENTED CONSTRUCTION. "Composite suicide risk" is not defined anywhere in the
#     analysis code; profileScore arrives precomputed. Its constituents are identified
#     here empirically so the manuscript can state what the measure is.
#
# PRIVACY. repo/Data/scalesWithComposite.csv is controlled-access and gitignored. This
# script follows the convention rating_covariate_matrix.R sets: AGGREGATE STATISTICS ONLY
# (r, n, p, alpha, coefficients). No participant-level value is written.
#
# Writes: group/composite_risk_stress_test.txt
# =============================================================================
suppressPackageStartupMessages({ library(data.table) })
ROOT <- Sys.getenv("MINDLOCK_ROOT", unset = "/media/normega/BigStore/Mindlock")
BEH  <- file.path(ROOT, "repo", "Data", "BehavioralProcessed.csv")
SCAL <- file.path(ROOT, "repo", "Data", "scalesWithComposite.csv")
OUT  <- file.path(ROOT, "group", "composite_risk_stress_test.txt")
stopifnot(file.exists(BEH), file.exists(SCAL))
con <- file(OUT, "w"); sink(con, split = TRUE)
cat("Stress test: distress reactivity x composite suicide risk\n")
cat("Aggregate statistics only; scalesWithComposite.csv is controlled-access.\n")
cat("Generated:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")

## ---- rating summaries, construction identical to rating_covariate_matrix.R ----
B <- fread(BEH)[trial_type == "FullBlock" & !is.na(imgrating) & !is.na(afrating)]
B[, mode := ifelse(frame == "Sense", "Dec", "Anal")]
B[, cont := ifelse(content == "S", "S", "N")]
B[, cell := paste0(mode, "_", cont)]
W <- dcast(B, subid + run ~ cell, value.var = c("imgrating", "afrating"))
need <- c(outer(c("imgrating", "afrating"), c("Anal_N","Anal_S","Dec_N","Dec_S"), paste, sep = "_"))
W <- W[complete.cases(W[, ..need])]
mkc <- function(p) (W[[paste0(p,"_Dec_S")]] + W[[paste0(p,"_Anal_S")]]) / 2 -
                   (W[[paste0(p,"_Dec_N")]] + W[[paste0(p,"_Anal_N")]]) / 2
W[, distress_content  := mkc("afrating")]
W[, vividness_content := mkc("imgrating")]
P <- W[, .(distress_content = mean(distress_content),
           vividness_content = mean(vividness_content)), by = subid]

# subid is integer in one file and a string in the other; normalise exactly as
# rating_covariate_matrix.R does so the merged sample matches the published one.
key <- function(x) sprintf("sub-%03d", as.integer(gsub("\\D", "", as.character(x))))
S <- fread(SCAL); S[, sid := key(subid)]; S[, subid := NULL]
# Overlay the corrected composite (code/profile_score.R, DepEps winsorised) in place of the
# precomputed 2025 column, so this diagnostic describes the score the imaging analyses
# actually used. The two renderings correlate r = +0.993; RISK_CSV overrides the path.
RCSV <- Sys.getenv("RISK_CSV", unset = file.path(ROOT, "group", "profileScore.csv"))
if (file.exists(RCSV)) {
  R <- fread(RCSV); R[, sid := key(subid)]
  S[, profileScore := NULL]
  S <- merge(S, R[, .(sid, profileScore)], by = "sid", all.x = TRUE)
  cat("risk composite overlaid from", basename(RCSV), "\n")
}
P[, sid := key(subid)]
D <- merge(P, S, by = "sid")
cat(sprintf("merged n = %d (behavioural %d, scales %d)\n\n", nrow(D), nrow(P), nrow(S)))

## ---- 1. what IS profileScore? -------------------------------------------------
cand <- setdiff(names(S), c("subid", "sid", "profileScore", "V1", ""))
cand <- cand[sapply(S[, ..cand], is.numeric)]
cat("=== 1. Composite construction: correlation of profileScore with each scale ===\n")
cc <- rbindlist(lapply(cand, function(v) {
  ok <- complete.cases(S[[v]], S$profileScore)
  data.table(scale = v, n = sum(ok), r = cor(S[[v]][ok], S$profileScore[ok]))
}))[order(-abs(r))]
print(cc[, .(scale, n, r = round(r, 3))])

# A z-scored unit-weighted composite is the usual construction. Test it: if profileScore
# is the mean of z-scores over some subset, that subset's z-mean will correlate ~1.0.
zs <- function(x) (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
top <- cc[abs(r) > 0.5, scale]
if (length(top) >= 2) {
  Z <- as.data.table(lapply(S[, ..top], zs))
  guess <- rowMeans(Z, na.rm = TRUE)
  ok <- complete.cases(guess, S$profileScore)
  cat(sprintf("\nUnit-weighted z-mean of {%s}\n  correlates r = %.4f with profileScore (n = %d)\n",
              paste(top, collapse = ", "), cor(guess[ok], S$profileScore[ok]), sum(ok)))
  # Cronbach's alpha over those constituents -> a reliability for the composite
  Zc <- Z[complete.cases(Z)]
  k <- ncol(Zc); vi <- sum(sapply(Zc, var)); vt <- var(rowSums(Zc))
  alpha <- (k / (k - 1)) * (1 - vi / vt)
  cat(sprintf("  Cronbach's alpha over those %d constituents = %.3f (n = %d)\n", k, alpha, nrow(Zc)))
  ALPHA <- alpha
} else ALPHA <- NA_real_

# If it is ANY linear combination of the measured scales, a regression on all of them
# recovers it exactly (R2 = 1). A shortfall means it uses something not in this file --
# unmeasured items, non-linear scoring, or clinical judgement.
Sc <- S[, c(cand, "profileScore"), with = FALSE]
Sc <- Sc[complete.cases(Sc)]
fit <- lm(profileScore ~ ., data = Sc)
cat(sprintf("\nprofileScore regressed on all %d scales: R2 = %.4f (n = %d)\n",
            length(cand), summary(fit)$r.squared, nrow(Sc)))
cat(if (summary(fit)$r.squared > 0.999)
      "  -> it IS a linear combination of these scales; weights are recoverable.\n"
    else paste0("  -> NOT reproducible from these scales alone. Its construction uses\n",
                "     something not in this file, so the composite must be documented\n",
                "     from the source rather than inferred here.\n"))

## ---- 2. the headline correlations, with a ceiling ------------------------------
cat("\n=== 2. Headline correlations against an attenuation ceiling ===\n")
REL_MEAS <- c(distress_content = 0.839, vividness_content = 0.741)  # SB(4), rating_covariate_matrix.R
cat(sprintf("Rating reliabilities are the published Spearman-Brown four-run values.\n"))
cat(sprintf("Composite reliability taken as alpha = %.3f (estimated above).\n\n",
            ifelse(is.na(ALPHA), NA, ALPHA)))
for (m in names(REL_MEAS)) {
  ok <- complete.cases(D[[m]], D$profileScore)
  r  <- cor(D[[m]][ok], D$profileScore[ok]); n <- sum(ok)
  ceil <- sqrt(REL_MEAS[[m]] * ALPHA)
  cat(sprintf("%-18s r = %+.3f (n = %d)   ceiling = %.3f   %s\n", m, r, n, ceil,
              if (abs(r) > ceil) "*** ABOVE ITS CEILING ***" else "within ceiling"))
}

## ---- 3. does it survive depression severity? -----------------------------------
cat("\n=== 3. Partial correlations controlling for PHQ (depression severity) ===\n")
pcor <- function(x, y, z) {
  ok <- complete.cases(x, y, z); x <- x[ok]; y <- y[ok]; z <- z[ok]
  rx <- resid(lm(x ~ z)); ry <- resid(lm(y ~ z))
  n <- sum(ok); r <- cor(rx, ry); df <- n - 3
  tt <- r * sqrt(df / (1 - r^2))
  list(n = n, r = r, p = 2 * pt(-abs(tt), df))
}
cat(sprintf("%-18s %14s %10s %6s %10s\n", "measure", "r (zero-order)", "r | PHQ", "n", "p"))
for (m in names(REL_MEAS)) {
  ok <- complete.cases(D[[m]], D$profileScore)
  r0 <- cor(D[[m]][ok], D$profileScore[ok])
  pc <- pcor(D[[m]], D$profileScore, D$PHQ)
  cat(sprintf("%-18s %+18.3f %+10.3f %10d %10.4f\n", m, r0, pc$r, pc$n, pc$p))
}
cat("\nFor reference, PHQ's own associations:\n")
for (v in c("distress_content", "vividness_content", "profileScore")) {
  ok <- complete.cases(D[[v]], D$PHQ)
  ct <- cor.test(D[[v]][ok], D$PHQ[ok])
  cat(sprintf("  PHQ x %-18s r = %+.3f  p = %.4f  (n = %d)\n", v, ct$estimate, ct$p.value, sum(ok)))
}
sink(); close(con)
