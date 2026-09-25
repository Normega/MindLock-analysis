#!/usr/bin/env Rscript
# =============================================================================
# make_H4_figure.R — figure for the H4 reversal (DMN_pfc:ECN_pfc coupling)
#
# H4 predicted REDUCED prefrontal DMN-ECN coupling during decentered imagery.
# Observed: coupling is reliably INCREASED. This figure has to do three things
# at once, in this order of priority:
#   (A) show the effect honestly at the subject level, including the minority who
#       go the other way — no summary-only bar chart hiding the spread;
#   (B) make the direction-vs-prediction contrast unmissable, by drawing the
#       predicted region explicitly rather than describing it in a caption;
#   (C) show that the reversal is not an artefact of any analytic choice, via
#       a specification curve over all 12 pre-declared specifications.
#
# Panel C is the argument against "you got the sign by picking a pipeline":
# every one of the 12 specifications lands on the same side of zero.
#
# Reads : group/connectivity/connectivity_long.csv   (canonical = strict)
#         group/connectivity/variants/{strict,acc,wide}/H4H5_results.csv
# Writes: figures/H4_reversal.{png,pdf}
#
# Usage:  Rscript code/make_H4_figure.R
# =============================================================================

suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(ggdist); library(ggpubr)
})

ROOT <- Sys.getenv("MINDLOCK_ROOT", unset = "/media/normega/BigStore/Mindlock")
CONN <- file.path(ROOT, "group", "connectivity")
FIGD <- file.path(ROOT, "figures")
dir.create(FIGD, showWarnings = FALSE, recursive = TRUE)

# ---- palette (validated: CVD dE 24.7, normal-vision 33.6, both >= 3:1 on surface)
BLUE <- "#2a78d6"   # categorical slot 1 — sensitivity specifications, Analytic
ORNG <- "#eb6834"   # categorical slot 2 — pre-registered primary, Decentered
SURF <- "#fcfcfb"; INK <- "#0b0b0b"; INK2 <- "#52514e"; MUTED <- "#898781"
GRID <- "#e1e0d9"; AXIS <- "#c3c2b7"
PRED_FILL <- "#f0efec"   # neutral gray wash for the predicted region — NOT a
                         # status color: "predicted" is not "bad".

theme_ml <- function(base = 11) {
  theme_minimal(base_size = base, base_family = "sans") +
    theme(
      plot.background   = element_rect(fill = SURF, colour = NA),
      panel.background  = element_rect(fill = SURF, colour = NA),
      panel.grid.minor  = element_blank(),
      panel.grid.major  = element_line(colour = GRID, linewidth = 0.3),  # hairline, solid
      axis.line         = element_line(colour = AXIS, linewidth = 0.3),
      axis.ticks        = element_line(colour = AXIS, linewidth = 0.3),
      axis.text         = element_text(colour = INK2),
      axis.title        = element_text(colour = INK2),
      plot.title        = element_text(colour = INK, face = "bold", size = base + 1.5),
      plot.subtitle     = element_text(colour = INK2, size = base - 0.5, lineheight = 1.15),
      plot.caption      = element_text(colour = MUTED, size = base - 2, hjust = 0),
      legend.text       = element_text(colour = INK2),
      legend.title      = element_blank(),
      legend.position   = "top",
      legend.justification = "left"
    )
}

# ---- data: confirmatory cell -------------------------------------------------
d <- fread(file.path(CONN, "connectivity_long.csv"))
h4 <- d[hypothesis == "H4" & window == "maint" & signal == "med" & content == "all"]
# Two rows per participant (one per mode). Was hardcoded to 110L (N=55); that broke when
# sub-093 was re-included at N=56. Assert the STRUCTURE, not the sample size.
stopifnot(nrow(h4) %% 2L == 0L, uniqueN(h4$subject) * 2L == nrow(h4), uniqueN(h4$mode) == 2L)
w <- dcast(h4, subject ~ mode, value.var = "z")
w[, diff := Decentered - Analytic]
n_up <- sum(w$diff > 0); n_tot <- nrow(w)
tt <- t.test(w$diff)
cat(sprintf("n=%d  increased=%d (%.0f%%)  mean diff=%+.4f [%+.4f, %+.4f]\n",
            n_tot, n_up, 100 * n_up / n_tot, mean(w$diff), tt$conf.int[1], tt$conf.int[2]))

# ---- Panel A: paired subject-level values -----------------------------------
lng <- melt(w[, .(subject, Analytic, Decentered)], id.vars = "subject",
            variable.name = "mode", value.name = "z")
lng[, mode := factor(mode, levels = c("Analytic", "Decentered"))]
msum <- lng[, .(m = mean(z), se = sd(z) / sqrt(.N)), by = mode]
msum[, `:=`(lo = m - 1.96 * se, hi = m + 1.96 * se)]

pA <- ggplot(lng, aes(mode, z)) +
  geom_line(aes(group = subject), colour = MUTED, linewidth = 0.25, alpha = 0.35) +
  geom_point(aes(colour = mode), size = 1.1, alpha = 0.5) +
  geom_errorbar(data = msum, aes(y = m, ymin = lo, ymax = hi, colour = mode),
                width = 0.06, linewidth = 0.9) +
  geom_point(data = msum, aes(y = m, colour = mode), size = 3.4) +
  geom_point(data = msum, aes(y = m), size = 3.4, shape = 21,
             fill = NA, colour = SURF, stroke = 0.7) +   # 2px surface ring
  geom_text(data = msum, aes(y = m, colour = mode, label = sprintf("%.3f", m)),
            hjust = -0.45, size = 3.1, fontface = "bold", show.legend = FALSE) +
  scale_colour_manual(values = c(Analytic = BLUE, Decentered = ORNG)) +
  labs(title = "A   Every subject, both modes",
       subtitle = sprintf("DMN-ECN prefrontal coupling, maintenance window.\n%d of %d subjects increased under decentering.", n_up, n_tot),
       x = NULL, y = "Coupling (Fisher z)") +
  theme_ml() + theme(legend.position = "none")

# ---- Panel B: within-subject change, against the predicted region ------------
xr <- range(w$diff); pad <- diff(xr) * 0.12
pB <- ggplot(w, aes(x = diff)) +
  annotate("rect", xmin = xr[1] - pad, xmax = 0, ymin = -Inf, ymax = Inf,
           fill = PRED_FILL, colour = NA) +
  annotate("text", x = xr[1] - pad * 0.5, y = 0.97, hjust = 0, vjust = 1,
           label = "H4 predicted\nthis side", size = 3.0, colour = MUTED, lineheight = 1.05) +
  stat_dots(quantiles = NA, colour = NA, fill = ORNG, alpha = 0.75, dotsize = 0.9) +
  geom_vline(xintercept = 0, colour = INK, linewidth = 0.4) +
  annotate("segment", x = tt$conf.int[1], xend = tt$conf.int[2], y = -0.07, yend = -0.07,
           colour = INK, linewidth = 0.9) +
  annotate("point", x = mean(w$diff), y = -0.07, size = 3.2, colour = INK) +
  annotate("text", x = mean(w$diff), y = -0.16, label = sprintf("mean %+.3f", mean(w$diff)),
           size = 3.1, colour = INK, fontface = "bold") +
  scale_x_continuous(limits = c(xr[1] - pad, xr[2] + pad)) +
  coord_cartesian(ylim = c(-0.22, 1)) +
  labs(title = "B   Within-subject change",
       subtitle = "Decentered - Analytic, one dot per subject.\nThe predicted direction is the shaded side; the data sit opposite.",
       x = "Change in coupling (Fisher z)", y = NULL) +
  theme_ml() +
  theme(axis.text.y = element_blank(), panel.grid.major.y = element_blank())

# ---- Panel C: specification curve over all 12 specifications ------------------
specs <- rbindlist(lapply(c("strict", "acc", "wide"), function(v) {
  r <- fread(file.path(CONN, "variants", v, "H4H5_results.csv"))
  r <- r[hypothesis == "H4"]
  r[, pfc := v][]
}))
cell <- function(a) {
  a <- sub("^sensitivity: ", "", a)
  a <- sub("^confirmatory$", "window=maint signal=med", a)
  a <- gsub("window=|signal=", "", a)
  sub(" ", " / ", a)
}
specs[, label := sprintf("%-6s  %s", pfc, cell(analysis))]
specs[, primary := (pfc == "strict" & analysis == "confirmatory")]
setorder(specs, -est)
specs[, label := factor(label, levels = label)]

# must extend below zero: the zero line and the predicted region are the point of
# this panel, and every CI here is strictly positive.
xlo <- min(-0.045, min(specs$ci_lo) - 0.02)
pC <- ggplot(specs, aes(x = est, y = label)) +
  annotate("rect", xmin = xlo, xmax = 0, ymin = -Inf, ymax = Inf,
           fill = PRED_FILL, colour = NA) +
  annotate("text", x = xlo + 0.004, y = levels(specs$label)[nrow(specs)],
           hjust = 0, vjust = -0.9,
           label = "H4 predicted this side", size = 3.0, colour = MUTED) +
  geom_vline(xintercept = 0, colour = INK, linewidth = 0.4) +
  geom_errorbar(aes(xmin = ci_lo, xmax = ci_hi, colour = primary),
                orientation = "y", width = 0, linewidth = 0.8) +
  geom_point(aes(colour = primary), size = 2.6) +
  geom_point(size = 2.6, shape = 21, fill = NA, colour = SURF, stroke = 0.6) +
  scale_colour_manual(values = c(`FALSE` = BLUE, `TRUE` = ORNG),
                      labels = c(`FALSE` = "pre-declared sensitivity specification",
                                 `TRUE`  = "pre-registered primary (strict / maint / median)"),
                      breaks = c(TRUE, FALSE)) +
  scale_x_continuous(limits = c(xlo, max(specs$ci_hi) + 0.025)) +
  labs(title = "C   All 12 pre-declared specifications land on the same side of zero",
       subtitle = "3 prefrontal definitions x 2 imagery windows x 2 signal summaries. Point = b, bar = 95% CI.",
       x = "Decentered - Analytic (Fisher z)", y = NULL) +
  theme_ml() +
  theme(axis.text.y = element_text(family = "mono", size = 8, hjust = 0),
        panel.grid.major.y = element_blank(),
        legend.key.spacing.x = unit(18, "pt"),
        legend.margin = margin(b = 6))

# ---- assemble ----------------------------------------------------------------
# Panels A and B are also reused in the main-text Figure 4 (code/make_fig4_coupling.R).
dir.create(file.path(FIGD, "figdata"), showWarnings = FALSE)
saveRDS(list(A = pA, B = pB), file.path(FIGD, "figdata", "fig4_panels_H4.rds"))
top <- ggarrange(pA, pB, ncol = 2, widths = c(1, 1.15))
fig <- ggarrange(top, pC, nrow = 2, heights = c(1, 1.05))
# NO EMBEDDED CAPTION. Everything explanatory belongs in the manuscript's figure legend.
# The block removed here also carried HARDCODED statistics (b = +0.099, t = 3.33,
# p_holm = .005, dz = +0.45) from the 2026-07-27 generation of the pipeline, superseded
# on 07-31 by +0.103, t = 3.62, p_holm = .002, dz = +0.49. The plotted data were current
# while the text baked beside them was not -- the same failure as E1_differentiation.R's
# CONCLUSION block and H4H5_models.R's hardcoded C1 rows. Text in an image cannot be
# regenerated, so it cannot be kept in step.

ggsave(file.path(FIGD, "H4_reversal.png"), fig, width = 11, height = 9.5, dpi = 300, bg = SURF)
ggsave(file.path(FIGD, "H4_reversal.pdf"), fig, width = 11, height = 9.5, bg = SURF)
cat("wrote figures/H4_reversal.{png,pdf}\n")
