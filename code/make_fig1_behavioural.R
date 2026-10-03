#!/usr/bin/env Rscript
# make_fig1_behavioural.R — Figure 1: the behavioural results.
#
#   Rscript code/make_fig1_behavioural.R
#
# THE POINTS THE FIGURE HAS TO MAKE.
#   A, B  Distress and vividness show two strong main effects and NO interaction, and the two
#         measures dissociate: content drives distress and none of vividness, while frame
#         drives both in opposite directions. Decentering made imagery MORE vivid and LESS
#         distressing — the signature of decentering rather than suppression.
#   C     Frame also changes the RELATION between them. Distress tracks vividness under the
#         Analytic frame and much less so under decentering: the manipulation partly decouples
#         how vivid an image is from how much it hurts. This is the mechanism A and B imply.
#   D     The one place a frame x content INTERACTION appears. Flanker trials follow each
#         imagery block, so RT indexes what the block left behind. After suicidal imagery,
#         Analytic blocks cost ~50 ms that Decentered blocks do not; after neutral imagery
#         frame makes no difference.
#
# DESIGN CHOICES, and why.
#   * Participant lines are drawn faintly in A, B and D. The claims are within-participant;
#     cell means alone would hide that the frame effect holds for most individuals while the
#     interaction in A and B does not.
#   * A and B share the 1-7 rating axis. Free scales would make the near-zero vividness
#     content effect look like the huge distress one.
#   * Mode is the colour dimension (MODE_PAL); content is x position. That maps the double
#     dissociation onto the two visual channels.
#   * C draws the model-implied fixed-effect lines, not per-participant OLS fits. The
#     per-participant fits are what the superseded two-stage test used and are exactly what
#     is unreliable here — drawing them would advertise the wrong estimator.
#   * D plots the primary trimmed set (200-3,000 ms). Untrimmed, 50 extreme trials — 33 of
#     them Analytic — swamp the panel and reverse what it shows.
#
# Reads : repo/Data/BehavioralProcessed.csv; analysis sample via code/analysis_sample.R
# Writes: figures/Figure1_behavioural.png
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(cowplot); library(lme4); library(lmerTest)
})
ROOT <- Sys.getenv("MINDLOCK_ROOT", unset = "/media/normega/BigStore/Mindlock")
source(file.path(ROOT, "code", "palette.R"))
LC <- lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 4e5))

# The SAME random-effects reduction the analysis script uses. It must be identical, or the
# panel annotations report a different p from the manuscript text for the same model.
fit_reduce <- function(forms, data) {
  fb <- NULL
  for (f in forms) {
    m <- suppressWarnings(try(lmer(f, data = data, REML = TRUE, control = LC), silent = TRUE))
    if (inherits(m, "try-error")) next
    if (is.null(fb)) fb <- m
    if (!isSingular(m, tol = 1e-4)) return(m)
  }
  fb
}

RAW  <- fread(file.path(ROOT, "repo/Data/BehavioralProcessed.csv"))
source(file.path(ROOT, "code", "analysis_sample.R"))
keep <- analysis_sample(ROOT)
mk <- function(d) {
  d[, Mode := factor(ifelse(frame == "Sense", "Decentered", "Analytic"),
                     levels = c("Decentered", "Analytic"))]
  d[, Content := factor(ifelse(content == "S", "Suicide", "Neutral"),
                        levels = c("Neutral", "Suicide"))]
  d[]
}
B <- mk(RAW[trial_type == "FullBlock" & !is.na(imgrating) & !is.na(afrating) & subid %in% keep])

cellmeans <- B[, .(distress = mean(afrating), vividness = mean(imgrating)),
               by = .(subid, Mode, Content)]

# Within-participant tests, recomputed here so the annotations cannot drift from the data.
stat <- function(v, d = cellmeans) {
  W <- dcast(d, subid ~ Mode + Content, value.var = v)
  W <- W[complete.cases(W)]
  g <- function(m, c) W[[paste(m, c, sep = "_")]]
  f <- function(x) { t <- t.test(x); list(m = mean(x), p = t$p.value, dz = mean(x)/sd(x)) }
  list(content = f(((g("Decentered","Suicide") + g("Analytic","Suicide")) -
                    (g("Decentered","Neutral") + g("Analytic","Neutral"))) / 2),
       frame   = f(((g("Decentered","Neutral") + g("Decentered","Suicide")) -
                    (g("Analytic","Neutral")  + g("Analytic","Suicide"))) / 2),
       inter   = f((g("Decentered","Suicide") - g("Decentered","Neutral")) -
                   (g("Analytic","Suicide")  - g("Analytic","Neutral"))),
       n = nrow(W))
}
SD <- stat("distress"); SV <- stat("vividness")
# APA omits the leading zero on statistics that cannot exceed 1, which p cannot. The manuscript
# writes "p = .119"; without the sub() the panels would read "p = 0.119" and disagree with it.
fp <- function(p) if (p < .001) "p < .001" else sprintf("p = %s", sub("^0", "", sprintf("%.3f", p)))

## ---- A, B: the 2x2 rating panels --------------------------------------------
panel <- function(d, v, title, ylab, ylim, brk) {
  dd <- d[, .(subid, Mode, Content, y = get(v))]
  mu <- dd[, .(y = mean(y), se = sd(y)/sqrt(.N)), by = .(Mode, Content)]
  ggplot(dd, aes(Content, y, colour = Mode, group = interaction(subid, Mode))) +
    geom_line(alpha = .13, linewidth = .3) +
    geom_line(data = mu, aes(group = Mode), linewidth = EMPH_LWD) +
    geom_errorbar(data = mu, aes(ymin = y - se, ymax = y + se, group = Mode),
                  width = .06, linewidth = .5) +
    geom_point(data = mu, aes(group = Mode), size = EMPH_SIZE) +
    scale_colour_manual(values = MODE_PAL, name = NULL) +
    scale_y_continuous(breaks = brk) +
    coord_cartesian(ylim = ylim) +           # clip the view, do NOT drop the observations
    labs(title = title, x = NULL, y = ylab) +
    theme_ml(11) +
    theme(legend.position = "none",
          plot.title = element_text(face = "bold", size = 11, colour = INK))
}
lab <- function(S) sprintf(
  "content  %+.2f  (d_z %+.2f, %s)\nmode     %+.2f  (d_z %+.2f, %s)\ninteraction %+.2f  (%s)",
  S$content$m, S$content$dz, fp(S$content$p),
  S$frame$m,   S$frame$dz,   fp(S$frame$p),
  S$inter$m,   fp(S$inter$p))

pA <- panel(cellmeans, "distress",  "A   Distress",  "rating (1–7)", c(1, 7), 1:7) +
  annotate("text", x = 0.62, y = 7, hjust = 0, vjust = 1, size = 2.6,
           colour = INK2, lineheight = 1.25, label = lab(SD))
pB <- panel(cellmeans, "vividness", "B   Vividness", "rating (1–7)", c(1, 7), 1:7) +
  annotate("text", x = 0.62, y = 2.0, hjust = 0, vjust = 1, size = 2.6,
           colour = INK2, lineheight = 1.25, label = lab(SV))

## ---- C: frame moderates the vividness -> distress relation -------------------
# Model as in behavioural_multilevel.R, collapsed over content — the relation the panel draws.
B[, viv_c := imgrating - mean(imgrating)]
B[, Mode2 := factor(Mode, levels = c("Analytic", "Decentered"))]
mC <- fit_reduce(list(afrating ~ viv_c * Mode2 + (1 + viv_c * Mode2 | subid),
                      afrating ~ viv_c * Mode2 + (1 + viv_c + Mode2 | subid),
                      afrating ~ viv_c * Mode2 + (1 + viv_c | subid)), B)
pC_p <- coef(summary(mC))["viv_c:Mode2Decentered", 5]
# Fixed-effect prediction with a 95% band from the fixed-effect covariance only.
grid <- CJ(viv_c = seq(min(B$viv_c), max(B$viv_c), length.out = 60),
           Mode2 = factor(c("Analytic", "Decentered"), levels = levels(B$Mode2)))
X  <- model.matrix(~ viv_c * Mode2, grid)
bt <- fixef(mC); V <- as.matrix(vcov(mC))
grid[, fit := as.vector(X %*% bt)]
grid[, se  := sqrt(rowSums((X %*% V) * X))]
grid[, `:=`(lo = fit - 1.96 * se, hi = fit + 1.96 * se,
            Mode = factor(Mode2, levels = c("Decentered", "Analytic")),
            vividness = viv_c + mean(B$imgrating))]
# Simple slopes read off the FITTED model, so the labels describe the lines actually drawn.
# Treatment coding with Analytic as reference: Decentered slope = viv_c + the interaction.
slA <- unname(bt["viv_c"]); slD <- unname(bt["viv_c"] + bt["viv_c:Mode2Decentered"])

pC <- ggplot() +
  geom_jitter(data = B, aes(imgrating, afrating, colour = Mode),
              width = .28, height = .28, size = .5, alpha = .22) +
  geom_ribbon(data = grid, aes(vividness, ymin = lo, ymax = hi, fill = Mode), alpha = .20) +
  geom_line(data = grid, aes(vividness, fit, colour = Mode), linewidth = EMPH_LWD) +
  scale_colour_manual(values = MODE_PAL, name = NULL) +
  scale_fill_manual(values = MODE_PAL, name = NULL, guide = "none") +
  scale_x_continuous(breaks = 1:7) + scale_y_continuous(breaks = 1:7) +
  coord_cartesian(xlim = c(0.9, 7.1), ylim = c(0.9, 7.1)) +
  labs(title = "C   Vividness and distress",
       x = "vividness rating (1–7)", y = "distress rating (1–7)") +
  annotate("text", x = 1.0, y = 7, hjust = 0, vjust = 1, size = 2.6, colour = INK2,
           lineheight = 1.25, label = sprintf(
             "slope, Analytic   %+.2f\nslope, Decentered %+.2f\nmoderation  %s",
             slA, slD, fp(pC_p))) +
  theme_ml(11) +
  theme(legend.position = "none",
        plot.title = element_text(face = "bold", size = 11, colour = INK))

## ---- D: the flanker after-effect --------------------------------------------
FL <- mk(RAW[trial_type == "FlankerTrial" & subid %in% keep & !is.na(RT) & !is.na(ACC) &
             ACC == 1 & RT >= 200 & RT <= 3000])
FL[, cong := factor(cuevalidity, levels = c("Cong", "Incong"))]
FLc <- FL[, .(rt = mean(RT)), by = .(subid, Mode, Content)]
SF  <- stat("rt", FLc)
FLm <- FL[, .(mode2 = factor(Mode, levels = c("Analytic", "Decentered")),
              cont2 = factor(Content, levels = c("Neutral", "Suicide")), RT, cong, subid)]
contrasts(FLm$mode2) <- contr.sum(2); contrasts(FLm$cont2) <- contr.sum(2)
contrasts(FLm$cong)  <- contr.sum(2)
mD <- suppressWarnings(lmer(RT ~ mode2 * cont2 + cong + (1 + mode2 | subid), data = FLm,
                            control = LC))
pD_ix <- coef(summary(mD))["mode21:cont21", 5]

# D draws the two modes as SEPARATE COLOURED SERIES, because the panel's job is to show where
# the interaction lives: the modes are indistinguishable after neutral imagery and separate
# after suicidal imagery. That is a statement about two series, and a difference score can only
# assert it.
#
# Raw RT cannot carry it — the between-participant SD is 391 ms against a ~48 ms effect, which
# is what an earlier version of this panel worked around by plotting the difference. Centring
# each participant's four cell means on THEIR OWN mean removes exactly that between-participant
# term while leaving the within-participant structure the test is about; the centred SD is
# 89 ms, so the effect is legible on an axis that still shows every participant.
#
# Restricted to participants with all four cells, so the centring is balanced and each visible
# gap equals the tested within-participant difference (Neutral -7.4 ms, Suicide +48.2 ms).
# Two of the 53 are dropped by that rule; the previous difference-score panel dropped the same
# two, since it required both modes present within a content.
FLw   <- dcast(FLc, subid ~ Mode + Content, value.var = "rt")
FLw   <- FLw[complete.cases(FLw)]
FLcc  <- FLc[subid %in% FLw$subid]
FLcc[, cen := rt - mean(rt), by = subid]
muD   <- FLcc[, .(m = mean(cen), se = sd(cen)/sqrt(.N)), by = .(Mode, Content)]
ct <- as.data.frame(pairs(emmeans::emmeans(mD, ~ mode2 | cont2)))
pD <- ggplot(FLcc, aes(Content, cen, colour = Mode)) +
  geom_hline(yintercept = 0, colour = AXIS, linetype = "22", linewidth = .4) +
  geom_line(aes(group = interaction(subid, Mode)), alpha = .11, linewidth = .3) +
  geom_line(data = muD, aes(y = m, group = Mode), linewidth = EMPH_LWD) +
  geom_errorbar(data = muD, aes(y = m, ymin = m - se, ymax = m + se, group = Mode),
                width = .06, linewidth = .5) +
  geom_point(data = muD, aes(y = m, group = Mode), size = EMPH_SIZE) +
  # Mode is identified by the shared legend below the panels, as in A-C.
  scale_colour_manual(values = MODE_PAL, name = NULL) +
  scale_x_discrete(expand = expansion(mult = c(0.16, 0.16))) +
  coord_cartesian(ylim = c(-250, 250)) +   # clips a few participant lines, drops no observation
  labs(title = "D   Flanker RT after the block",
       x = NULL, y = "RT, centred within participant (ms)") +
  # Labelled as multilevel estimates because that is what they are: the drawn points are the
  # raw centred cell means, the model additionally adjusts for congruency and random slopes.
  # They agree on Suicide (+48 drawn, +52 modelled) and both round to zero on Neutral.
  annotate("text", x = 0.44, y = 250, hjust = 0, vjust = 1, size = 2.6,
           colour = INK2, lineheight = 1.25, label = sprintf(
             "analytic - decentered\n(multilevel estimates)\nafter neutral    %+.0f ms  (%s)\nafter suicidal   %+.0f ms  (%s)\ninteraction  %s",
             ct$estimate[ct$cont2 == "Neutral"], fp(ct$p.value[ct$cont2 == "Neutral"]),
             ct$estimate[ct$cont2 == "Suicide"], fp(ct$p.value[ct$cont2 == "Suicide"]),
             fp(pD_ix))) +
  theme_ml(11) +
  theme(legend.position = "none",
        plot.title = element_text(face = "bold", size = 11, colour = INK))

leg <- get_legend(panel(cellmeans, "distress", "", "", c(1, 7), 1:7) +
  theme(legend.position = "bottom", legend.title = element_blank(),
        legend.text = element_text(size = 9, colour = INK)))

# NO EMBEDDED TITLE OR NOTE. Everything explanatory belongs in the manuscript's figure
# legend: journals typeset legends themselves, and text baked into the image cannot be
# edited, translated or made accessible. The only text drawn here is what the picture
# cannot carry otherwise -- axis labels, panel letters, the legend key.
final <- plot_grid(plot_grid(pA, pB, pC, pD, nrow = 2, align = "hv", axis = "tblr"),
                   leg, ncol = 1, rel_heights = c(1.9, 0.08)) +
  theme(plot.background = element_rect(fill = SURF, colour = NA))
ggsave(file.path(ROOT, "figures", "Figure1_behavioural.png"), final,
       width = 7.8, height = 8.9, dpi = 400, bg = SURF)
cat(sprintf("SAVED figures/Figure1_behavioural.png  (ratings n = %d, flanker n = %d)\n",
            SD$n, SF$n))
for (nm in c("distress", "vividness")) {
  S <- if (nm == "distress") SD else SV
  cat(sprintf("  %-10s content %+.3f (%s) | frame %+.3f (%s) | interaction %+.3f (%s)\n",
              nm, S$content$m, fp(S$content$p), S$frame$m, fp(S$frame$p),
              S$inter$m, fp(S$inter$p)))
}
cat(sprintf("  %-10s moderation of vividness->distress by frame: %s  (slopes: Analytic %+.2f, Decentered %+.2f)\n",
            "panel C", fp(pC_p), slA, slD))
cat(sprintf("  %-10s frame x content interaction: %s\n", "panel D", fp(pD_ix)))
