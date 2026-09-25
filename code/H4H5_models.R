#!/usr/bin/env Rscript
# =============================================================================
# H4H5_models.R — multilevel models for the pre-registered connectivity hypotheses
#
# Reads  group/connectivity/connectivity_long.csv   (from build_connectivity.py)
# Writes group/connectivity/H4H5_results.txt        (human-readable report)
#        group/connectivity/H4H5_results.csv        (tidy model table)
#        group/connectivity/H4H5_figure.png         (per-pair paired plot)
#
# The registered test (OSF xctf6, pp. 6-7) is, for each network pair:
#
#     Correlation ~ Mode + (1 | ParticipantID)
#
# on Fisher-z values, one per participant per mode, collapsed over content.
#
#   H4   DMN_pfc:ECN_pfc  — predicted REDUCED in decentered vs analytic  (negative)
#   H5a  SMN:SAL          — predicted INCREASED in decentered            (positive)
#   H5b  VIS:SAL          — predicted INCREASED in decentered            (positive)
#
# Decisions C1-C6 in Docs/Preregistration_Deviations.md were locked before
# build_connectivity.py was first run. Confirmatory rows are window=maint,
# signal=med, content=all; everything else here is pre-declared sensitivity or
# clearly-labelled exploratory.
#
# Usage:  Rscript code/H4H5_models.R
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(lmerTest)
})

ROOT <- Sys.getenv("MINDLOCK_ROOT", unset = "/media/normega/BigStore/Mindlock")
CONN <- file.path(ROOT, "group", "connectivity")
INFILE <- file.path(CONN, "connectivity_long.csv")

if (!file.exists(INFILE)) {
  stop("missing ", INFILE, " — run code/build_connectivity.py first")
}

# Pre-registered directional predictions: sign of (Decentered - Analytic).
PRED <- c(H4 = -1, H5a = +1, H5b = +1)
PRED_TXT <- c(
  H4  = "reduced in decentered (negative)",
  H5a = "increased in decentered (positive)",
  H5b = "increased in decentered (positive)"
)

dt <- fread(INFILE)
# Analytic is the reference level, so the Mode coefficient reads directly as
# (Decentered - Analytic) — the direction the hypotheses are phrased in.
dt[, mode := factor(mode, levels = c("Analytic", "Decentered"))]
dt[, subject := factor(subject)]

# ── Model helpers ────────────────────────────────────────────────────────────

#' Fit z ~ mode + (1|subject) for one hypothesis and return a tidy row.
#' With exactly two balanced observations per subject this is equivalent to a
#' paired t-test; the paired test is computed alongside as a cross-check, and is
#' what to trust if the random intercept hits a singular fit.
fit_pair <- function(d, hyp, label) {
  d <- d[hypothesis == hyp]
  if (!nrow(d)) return(NULL)

  m <- lmerTest::lmer(z ~ mode + (1 | subject), data = d,
                      control = lmerControl(calc.derivs = FALSE))
  co <- summary(m)$coefficients
  if (!"modeDecentered" %in% rownames(co)) return(NULL)

  est <- co["modeDecentered", "Estimate"]
  se  <- co["modeDecentered", "Std. Error"]
  df  <- co["modeDecentered", "df"]
  tv  <- co["modeDecentered", "t value"]
  pv  <- co["modeDecentered", "Pr(>|t|)"]
  crit <- qt(0.975, df)

  # Paired t-test on the per-subject difference (exact equivalent when balanced)
  w <- dcast(d, subject ~ mode, value.var = "z")
  w <- w[complete.cases(w)]
  pt <- if (nrow(w) > 1) t.test(w$Decentered, w$Analytic, paired = TRUE) else NULL
  # Cohen's dz for the paired difference
  diffs <- w$Decentered - w$Analytic
  dz <- if (length(diffs) > 1 && sd(diffs) > 0) mean(diffs) / sd(diffs) else NA_real_

  data.table(
    analysis   = label,
    hypothesis = hyp,
    pair       = d$pair[1],
    n          = length(unique(d$subject)),
    n_paired   = nrow(w),
    est        = est,
    se         = se,
    ci_lo      = est - crit * se,
    ci_hi      = est + crit * se,
    df         = df,
    t          = tv,
    p          = pv,
    dz         = dz,
    p_paired   = if (is.null(pt)) NA_real_ else pt$p.value,
    singular   = isSingular(m),
    predicted  = PRED[[hyp]],
    dir_ok     = sign(est) == PRED[[hyp]]
  )
}

fit_all <- function(d, label) {
  rbindlist(lapply(names(PRED), function(h) fit_pair(d, h, label)), fill = TRUE)
}

fmt_p <- function(p) ifelse(is.na(p), "  NA", ifelse(p < .001, "<.001", sprintf("%.3f", p)))

report_block <- function(res, title, note = NULL) {
  cat("\n", title, "\n", sep = "")
  cat(strrep("-", nchar(title)), "\n", sep = "")
  if (!is.null(note)) cat(note, "\n", sep = "")
  if (!nrow(res)) { cat("  (no rows)\n"); return(invisible()) }
  for (i in seq_len(nrow(res))) {
    r <- res[i]
    cat(sprintf(
      "  %-4s %-16s  b = %+.4f [%+.4f, %+.4f]  t(%.1f) = %+.2f  p = %s  dz = %+.2f  %s\n",
      r$hypothesis, r$pair, r$est, r$ci_lo, r$ci_hi, r$df, r$t,
      fmt_p(r$p), r$dz,
      if (isTRUE(r$dir_ok)) "direction: AS PREDICTED" else "direction: OPPOSITE to prediction"))
    if (isTRUE(r$singular))
      cat("        note: singular random-intercept fit; paired-t p = ",
          fmt_p(r$p_paired), " (equivalent test)\n", sep = "")
  }
}

# ── 1. Confirmatory ──────────────────────────────────────────────────────────

conf_dat <- dt[window == "maint" & signal == "med" & content == "all"]
conf <- fit_all(conf_dat, "confirmatory")
# Three pre-registered pairs — control the family across them.
conf[, p_holm := p.adjust(p, method = "holm")]

# ── 2. Sensitivity: window x signal (pre-declared, C2/C3) ────────────────────

sens <- rbindlist(lapply(
  split(dt[content == "all"], by = c("window", "signal"), drop = TRUE),
  function(d) fit_all(d, sprintf("sensitivity: window=%s signal=%s",
                                 d$window[1], d$signal[1]))
), fill = TRUE)
sens <- sens[analysis != "sensitivity: window=maint signal=med"]  # that IS the confirmatory

# ── 3. Exploratory: Mode x Content (C4) ──────────────────────────────────────

expl_dat <- dt[window == "maint" & signal == "med" & content != "all"]
expl_dat[, content := factor(content, levels = c("Neutral", "Suicide"))]
expl <- rbindlist(lapply(names(PRED), function(h) {
  d <- expl_dat[hypothesis == h]
  if (!nrow(d)) return(NULL)
  m <- lmerTest::lmer(z ~ mode * content + (1 | subject), data = d,
                      control = lmerControl(calc.derivs = FALSE))
  co <- as.data.table(summary(m)$coefficients, keep.rownames = "term")
  setnames(co, c("term", "est", "se", "df", "t", "p"))
  co[, `:=`(hypothesis = h, pair = d$pair[1])]
  co[term != "(Intercept)"]
}), fill = TRUE)

# ── 4. Report ────────────────────────────────────────────────────────────────

OUT_TXT <- file.path(CONN, "H4H5_results.txt")
con <- file(OUT_TXT, open = "wt")
sink(con, split = TRUE)

cat("H4/H5 — between-network connectivity, multilevel models\n")
cat("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n", sep = "")
cat("Input:     ", INFILE, "\n", sep = "")
cat("Model:     z ~ Mode + (1 | ParticipantID), Fisher-z, Analytic = reference\n")
cat("           so b = Decentered - Analytic\n")
cat("R:         ", R.version.string, "\n", sep = "")
cat("\nPre-registered predictions:\n")
for (h in names(PRED)) cat(sprintf("  %-4s %s\n", h, PRED_TXT[[h]]))

cat("\n\n=== 1. CONFIRMATORY (registered) ===\n")
cat("window = Maintenance only, signal = median, collapsed over content.\n")
report_block(conf, "Fixed effect of Mode")
cat("\n  Holm-adjusted across the three registered pairs:\n")
for (i in seq_len(nrow(conf)))
  cat(sprintf("    %-4s p = %-6s -> p_holm = %s\n",
              conf$hypothesis[i], fmt_p(conf$p[i]), fmt_p(conf$p_holm[i])))

cat("\n  Descriptives (mean Fisher-z by mode):\n")
desc <- conf_dat[, .(mean_z = mean(z), sd_z = sd(z), n = .N), by = .(hypothesis, pair, mode)]
setorder(desc, hypothesis, mode)
for (i in seq_len(nrow(desc)))
  cat(sprintf("    %-4s %-16s %-11s n=%2d  z = %+.3f (sd %.3f)\n",
              desc$hypothesis[i], desc$pair[i], as.character(desc$mode[i]),
              desc$n[i], desc$mean_z[i], desc$sd_z[i]))

cat("\n\n=== 2. SENSITIVITY (pre-declared) ===\n")
for (a in unique(sens$analysis)) report_block(sens[analysis == a], a)

cat("\n\n=== 3. EXPLORATORY: Mode x Content (labelled non-confirmatory) ===\n")
cat("Not part of the registered test. The Mode:Content term is the connectivity\n")
cat("analogue of H2. Note build_connectivity.py dropped 12 short content-level\n")
cat("cells (<100 TRs), so this model is less balanced than the confirmatory one.\n")
for (h in names(PRED)) {
  e <- expl[hypothesis == h]
  if (!nrow(e)) next
  cat("\n  ", h, " ", e$pair[1], "\n", sep = "")
  for (i in seq_len(nrow(e)))
    cat(sprintf("    %-26s b = %+.4f  t(%.1f) = %+.2f  p = %s\n",
                e$term[i], e$est[i], e$df[i], e$t[i], fmt_p(e$p[i])))
}

cat("\n\n=== Interpretation guards ===\n")
cat("* N = 55 gives 80% power for dz ~ 0.38. The pre-registration itself notes\n")
cat("  N = 68 would be needed for d = .5, so null results here do not cleanly\n")
cat("  distinguish 'no effect' from 'underpowered'. Report the CI, not just p.\n")
cat("* H5b VIS:SAL runs on ~83% of the registered VIS network (posterior\n")
cat("  occipital rim outside functional coverage) — see deviations C6.\n")
cat("* 'strict' is the primary PFC definition for H4 (DMN_pfc = 3480 vox); acc\n")
cat("  (3846) and wide (4085) are the pre-declared C1 sensitivity analyses, run\n")
cat("  via code/H4H5_pfc_sensitivity.sh and stored under group/connectivity/\n")
cat("  variants/. H4 holds under all three; read from the variant outputs rather than\n")
cat("  typed here, because a hardcoded copy of these numbers went stale once already\n")
cat("  (see the E1 script's CONCLUSION block for the same failure):\n")
vf <- file.path(CONN, "variants", c("strict", "acc", "wide"), "H4H5_results.csv")
if (all(file.exists(vf))) {
  for (v in c("strict", "acc", "wide")) {
    r <- fread(file.path(CONN, "variants", v, "H4H5_results.csv"))[
           hypothesis == "H4" & analysis == "confirmatory"]
    cat(sprintf("     %-7s b = %+.4f [%+.4f, %+.4f]  t = %+.2f  p = %.4f  dz = %+.2f\n",
                v, r$est, r$ci_lo, r$ci_hi, r$t, r$p, r$dz))
  }
} else {
  cat("     (variant outputs absent — run code/H4H5_pfc_sensitivity.sh)\n")
}
cat("  NOTE: results generated before 2026-07-27 reported the *acc* masks as the\n")
cat("  primary (b = +0.0954). The masks had been overwritten by an acc run and\n")
cat("  backed up under the 'strict' label, so every 'strict' figure up to that\n")
cat("  point was acc-derived. Corrected; see group/connectivity/C1_PFC_sensitivity.md.\n")

sink()
close(con)

# ── 5. Machine-readable table + figure ───────────────────────────────────────

all_res <- rbindlist(list(conf, sens), fill = TRUE)
fwrite(all_res, file.path(CONN, "H4H5_results.csv"))

ok <- tryCatch({
  library(ggplot2)
  pd <- copy(conf_dat)
  pd[, hyp_lab := paste0(hypothesis, "  ", pair)]
  p <- ggplot(pd, aes(x = mode, y = z, group = subject)) +
    geom_line(alpha = 0.22, linewidth = 0.3) +
    geom_point(alpha = 0.35, size = 0.9) +
    stat_summary(aes(group = 1), fun = mean, geom = "line",
                 colour = "#c1121f", linewidth = 1.1) +
    stat_summary(aes(group = 1), fun.data = mean_se, geom = "pointrange",
                 colour = "#c1121f", linewidth = 0.9, size = 0.5) +
    facet_wrap(~ hyp_lab, scales = "free_y") +
    labs(x = NULL, y = "Fisher-z correlation",
         title = "Between-network connectivity by imagery mode",
         subtitle = "Maintenance window, median network signal, collapsed over content; red = mean +/- SE") +
    theme_bw(base_size = 11) +
    theme(panel.grid.minor = element_blank())
  ggsave(file.path(CONN, "H4H5_figure.png"), p,
         width = 9, height = 3.6, dpi = 200)
  TRUE
}, error = function(e) { message("figure skipped: ", conditionMessage(e)); FALSE })

cat("\nWrote:\n  ", OUT_TXT,
    "\n  ", file.path(CONN, "H4H5_results.csv"),
    if (ok) paste0("\n  ", file.path(CONN, "H4H5_figure.png")) else "", "\n", sep = "")
