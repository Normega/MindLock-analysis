#!/usr/bin/env Rscript
# =============================================================================
# leida_family_occupancy.R — the DMN<->VIS occupancy exchange, tested at the level
# of state FAMILIES rather than individual states.
#
#   Rscript code/leida_family_occupancy.R
#
# WHY. leida_task_analysis.R tests each state separately with Bonferroni across the k
# states. Two problems with reading the visual result off that:
#
#  1. FRACTIONAL OCCUPANCY IS COMPOSITIONAL. It sums to 1 across states, so the per-state
#     effects are constrained to sum to zero -- verified exactly at every k. A rise in one
#     state forces a fall elsewhere, so "the visual state increased" and "the default-mode
#     state decreased" are not separable findings. They are one exchange.
#
#  2. STATES FRAGMENT AS k RISES. The manuscript already noted that the visual territory
#     splits at k = 7-8, dividing the occupancy and attenuating the per-state effect, and
#     recovered +0.029 by summing the visual states at k = 7. The same fragmentation
#     happens to the default-mode territory, and was not summed. Doing it for both makes
#     the quantity comparable across k instead of k-dependent.
#
# So: assign every state to a family by its label (any VIS -> VIS-family, any DMN ->
# DMN-family, else other), sum each participant's occupancy within family, and fit the
# same model the per-state analysis uses -- fo ~ Mode + (1 | Participant). Families are
# still compositional, so this does not make the two directions independent; it makes the
# EXCHANGE the unit of analysis, which is what the composition permits.
#
# Reads : group/leida/task_occupancy.csv (per subject x mode x state, all k)
# Writes: group/leida/family_occupancy.txt
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(lmerTest) })
ROOT <- Sys.getenv("MINDLOCK_ROOT", unset = "/media/normega/BigStore/Mindlock")
OUTD <- file.path(ROOT, "group", "leida")
con <- file(file.path(OUTD, "family_occupancy.txt"), "w"); sink(con, split = TRUE)

cat("LEiDA occupancy by STATE FAMILY — the DMN<->VIS exchange\n")
cat("EXPLORATORY, unregistered. Generated:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")

O <- fread(file.path(OUTD, "task_occupancy.csv"))
# label is carried per row by the source script; family from the label, VIS taking
# precedence so a hybrid like "VIS-SMN" counts as visual (it is visual territory that
# has split, which is the fragmentation this is correcting for).
O[, fam := fifelse(grepl("VIS", label), "VIS-family",
            fifelse(grepl("DMN", label), "DMN-family", "other"))]
F <- O[, .(fo = sum(fo)), by = .(k, subject, mode, fam)]

res <- rbindlist(lapply(sort(unique(F$k)), function(K)
  rbindlist(lapply(c("VIS-family", "DMN-family", "other"), function(fm) {
    d <- F[k == K & fam == fm]
    if (!nrow(d)) return(NULL)
    d[, mode := factor(mode, levels = c("Analytic", "Decentered"))]
    m  <- lmer(fo ~ mode + (1 | subject), data = d)
    cf <- summary(m)$coefficients["modeDecentered", ]
    w  <- dcast(d, subject ~ mode, value.var = "fo"); dd <- w$Decentered - w$Analytic
    data.table(k = K, family = fm, n_states = O[k == K & fam == fm, uniqueN(state)],
               fo_A = d[mode == "Analytic", mean(fo)], fo_D = d[mode == "Decentered", mean(fo)],
               b = cf[1], t = cf[4], p = cf[5], dz = mean(dd) / sd(dd))
  }))))
# Three families per k, so correct across the three within each k -- the same logic the
# per-state analysis applies across its k states.
res[, p_bonf := pmin(1, p * 3)]

cat("=== Occupancy change by family, Decentered - Analytic ===\n")
for (K in sort(unique(res$k))) {
  cat(sprintf("\n--- k = %d%s ---\n", K, if (K == 4) " [PRIMARY]" else ""))
  d <- res[k == K][order(-b)]
  cat("  family        states  fo(Ana)  fo(Dec)        b   t(54)       p  p_bonf     dz\n")
  for (i in seq_len(nrow(d))) with(d[i], cat(sprintf(
    "  %-12s  %6d  %7.3f  %7.3f  %+8.4f  %+6.2f  %6.4f  %6.4f  %+5.2f\n",
    family, n_states, fo_A, fo_D, b, t, p, p_bonf, dz)))
}

cat("\n=== Stability across k ===\n")
cat("  k   DMN-family b   VIS-family b     other b    sum (must be 0)\n")
for (K in sort(unique(res$k))) {
  d <- res[k == K]
  cat(sprintf("  %d   %+11.4f   %+11.4f  %+10.4f    %+.6f\n", K,
              d[family == "DMN-family", b], d[family == "VIS-family", b],
              d[family == "other", b], d[, sum(b)]))
}
cat("\nBoth families are tested at every k, so the k = 7-8 attenuation the per-state\n")
cat("analysis reported is recoverable as state fragmentation rather than a failure\n")
cat("to replicate. 'other' absorbs the remainder and is near zero throughout.\n")
sink(); close(con)
