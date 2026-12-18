#!/usr/bin/env Rscript
# =============================================================================
# make_fig_task.R — task design figure (requested by L.T.W. and D.A., Oct 2026).
#
#   (A) One imagery block on a true time axis, with the first-level regressor
#       each segment feeds (make_firstlevel_fsf.py, variant A).
#   (B) The fixed four-block cycle and its four rotations, with the number of
#       runs that began at each point (counted from BehavioralProcessed.csv).
#   (C) One Flanker trial.
#
# Timings are the programmed values in StudyInfo/derived-experiment_timing_
# parameters.docx; generation/holding means are from the event files (S1.2).
# Hue = mode (palette.R); everything else is neutral.
#
# Writes: figures/Figure_task.png, figures/Figure_task.pdf
# =============================================================================

# Set Up ---------
## Load libraries ---------
packages <- c("ggplot2", "patchwork", "data.table")
new_packages <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
if (length(new_packages)) install.packages(new_packages)
for (thispack in packages) {
  library(thispack, character.only = TRUE, quietly = TRUE, verbose = FALSE)
}

ROOT <- Sys.getenv("MINDLOCK_ROOT", unset = "/media/normega/BigStore/Mindlock")
source(file.path(ROOT, "code", "palette.R"))
BEH <- file.path(ROOT, "repo", "Data", "BehavioralProcessed.csv")

FILL_FIX  <- "#EFEEEA"
FILL_TASK <- CONTEXT
FILL_HOLD <- NEUTRAL_HI

## ---- (A) one block --------------------------------------------------------
gen_m <- 10.9                                  # mean generation, s (S1.2)
seg <- data.table(
  start = c(0, 1, 1 + gen_m, 61, 64, 71.5, 72, 79.5, 81.5),
  end   = c(1, 1 + gen_m, 61, 64, 71.5, 72, 79.5, 81.5, 108.3),
  lab   = c("", "Generate", "Hold the image", "", "Vividness", "", "Distress",
            "", "Four Flanker trials"),
  dur   = c("1 s", "self-paced, ≤ 30 s\n(M 10.9 s)", "60 s − generation (M 49.1 s)",
            "3 s", "7.5 s", "0.5 s", "7.5 s", "2 s", "26.8 s"),
  kind  = c("fix", "task", "hold", "fix", "task", "fix", "task", "fix", "task"))
seg[, mid := (start + end) / 2]
seg[, small := (end - start) < 4]
fills <- c(fix = FILL_FIX, task = FILL_TASK, hold = FILL_HOLD)

# regressors (variant A): rating is one event spanning both ratings; Flanker
# events are 1 s at each trial, split by mode x congruency
ev <- data.table(
  start = c(1, 1 + gen_m, 64),
  end   = c(1 + gen_m, 61, 79.5),
  lab   = c("Generation", "Holding — primary model", "Rating"))
flk_on <- 81.5 + 0.8 + 1.0 + (0:3) * 6.7      # approximate trial positions

brk <- data.table(x0 = c(1, 79.5), x1 = c(61, 108.3),
                  lab = c("Generation + holding: fixed 60 s",
                          "Flanker probe: 28.8 s"))

yb <- 0; yt <- 1; yev <- -1.55
pA <- ggplot() +
  geom_rect(data = seg, aes(xmin = start, xmax = end, ymin = yb, ymax = yt, fill = kind),
            colour = SURF, linewidth = 0.4) +
  scale_fill_manual(values = fills, guide = "none") +
  geom_text(data = seg[lab != "" & !lab %in% c("Vividness", "Distress")],
            aes(mid, 0.5, label = lab, colour = kind == "hold"), size = 3.3, fontface = "bold") +
  geom_text(data = seg[lab %in% c("Vividness", "Distress")], aes(mid, 0.5, label = lab),
            size = 2.5, fontface = "bold", colour = INK) +
  scale_colour_manual(values = c(`TRUE` = SURF, `FALSE` = INK), guide = "none") +
  # durations: under the bar for wide segments, over it for the short fixations
  geom_text(data = seg[small == FALSE], aes(mid, -0.12, label = dur),
            size = 2.5, colour = INK2, vjust = 1, lineheight = 0.9) +
  geom_text(data = seg[small == TRUE], aes(mid, 1.1, label = dur),
            size = 2.4, colour = MUTED, vjust = 0) +
  # the generation/holding boundary moves with the button press
  annotate("segment", x = 1 + gen_m, xend = 1 + gen_m, y = yb - 0.02, yend = yt + 0.02,
           colour = INK, linewidth = 0.5, linetype = "22") +
  annotate("text", x = 1 + gen_m + 0.8, y = 0.86, label = "button press",
           size = 2.3, colour = SURF, hjust = 0, fontface = "italic") +
  # brackets
  geom_segment(data = brk, aes(x = x0, xend = x1, y = 1.55, yend = 1.55),
               colour = INK2, linewidth = 0.35) +
  geom_segment(data = brk, aes(x = x0, xend = x0, y = 1.55, yend = 1.45),
               colour = INK2, linewidth = 0.35) +
  geom_segment(data = brk, aes(x = x1, xend = x1, y = 1.55, yend = 1.45),
               colour = INK2, linewidth = 0.35) +
  geom_text(data = brk, aes((x0 + x1) / 2, 1.68, label = lab), size = 2.7,
            colour = INK2, vjust = 0) +
  # regressor row
  annotate("text", x = -1, y = yev + 0.18, label = "First-level\nregressors",
           hjust = 1, size = 2.5, colour = INK2, lineheight = 0.9) +
  geom_rect(data = ev, aes(xmin = start, xmax = end, ymin = yev, ymax = yev + 0.36),
            fill = NA, colour = INK2, linewidth = 0.4) +
  geom_rect(data = ev[2], aes(xmin = start, xmax = end, ymin = yev, ymax = yev + 0.36),
            fill = FILL_HOLD, colour = FILL_HOLD) +
  geom_text(data = ev, aes((start + end) / 2, yev + 0.18, label = lab,
            colour = lab == ev$lab[2]), size = 2.5) +
  geom_rect(aes(xmin = flk_on, xmax = flk_on + 1, ymin = yev, ymax = yev + 0.36),
            fill = INK2) +
  annotate("text", x = 95, y = yev - 0.12, label = "Flanker: mode × congruency",
           size = 2.5, colour = INK2, vjust = 1) +
  annotate("text", x = 62.5, y = yev - 0.12, label = "fixation and Flanker cue: implicit baseline",
           size = 2.3, colour = MUTED, vjust = 1, fontface = "italic") +
  scale_x_continuous(breaks = c(0, 20, 40, 60, 80, 100, 108.3),
                     labels = c("0", "20", "40", "60", "80", "100", "108.3 s"),
                     expand = expansion(mult = c(0.09, 0.01))) +
  scale_y_continuous(limits = c(yev - 0.45, 2.0), expand = c(0, 0)) +
  labs(title = "A   One imagery block", x = NULL, y = NULL) +
  theme_ml(10) +
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(), axis.text.y = element_blank(),
        axis.ticks.y = element_blank(), axis.line.y = element_blank(),
        axis.line.x = element_blank(), axis.ticks.x = element_line(colour = AXIS))

## ---- (B) the run cycle ----------------------------------------------------
cycle <- data.table(mode = c("Analytic", "Analytic", "Decentered", "Decentered"),
                    content = c("Neutral", "Suicidal", "Neutral", "Suicidal"),
                    frame = c("Judge", "Judge", "Sense", "Sense"),
                    cn = c("N", "S", "N", "S"))
d <- fread(BEH)
starts <- d[trial_type == "Generation"][order(subid, session, run, onset)][
  , .SD[1], by = .(subid, session, run)][, .N, by = .(frame, content)]
runs <- rbindlist(lapply(1:4, function(k) {
  ord <- cycle[c(k:4, seq_len(k - 1))]
  ord[, `:=`(pos = 1:4, row = k)]
  ord
}))
lab_rows <- merge(cycle[, .(row = 1:4, frame, cn)], starts,
                  by.x = c("frame", "cn"), by.y = c("frame", "content"))
setorder(lab_rows, row)
stopifnot(sum(lab_rows$N) == nrow(d[trial_type == "Generation"]) / 4)
lab_rows[, lab := sprintf("%d runs", N)]

pB <- ggplot(runs) +
  geom_tile(aes(pos, -row, fill = mode, alpha = content), width = 0.94, height = 0.78,
            colour = NA) +
  geom_text(aes(pos, -row, label = paste(mode, tolower(content), sep = "\n")),
            size = 2.5, colour = INK, lineheight = 0.9) +
  geom_text(data = lab_rows, aes(4.62, -row, label = lab), hjust = 0, size = 2.5,
            colour = INK2) +
  annotate("text", x = 0.35, y = -1:-4, label = paste("Start", 1:4), hjust = 1,
           size = 2.5, colour = INK2) +
  scale_fill_manual(values = MODE_PAL, guide = "none") +
  scale_alpha_manual(values = c(Neutral = 0.28, Suicidal = 0.85), guide = "none") +
  scale_x_continuous(limits = c(-0.4, 5.4), breaks = 1:4,
                     labels = paste("Block", 1:4), expand = c(0, 0)) +
  labs(title = "B   Four blocks per run, in a fixed cycle",
       subtitle = "The order never changed; each run began at one of its four points.\nNumber of runs (of 221) beginning at each point is shown at right.",
       x = NULL, y = NULL) +
  theme_ml(10) +
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(), axis.text.y = element_blank(),
        axis.line = element_blank(), axis.ticks = element_blank())

## ---- (C) one Flanker trial --------------------------------------------------
tr <- data.table(
  start = c(0, 0.8, 1.8, 1.9),
  end   = c(0.8, 1.8, 1.9, 6.7),
  lab   = c("Fixation", "Cue", "", "Target + flankers, then blank"),
  dur   = c("0.4–1.2 s\n(jittered)", "1 s", "0.1 s\nflankers", "response ≤ 4 s; window + blank = 4.8 s"),
  kind  = c("fix", "task", "task", "task"))
tr[, mid := (start + end) / 2]
pC <- ggplot(tr) +
  geom_rect(aes(xmin = start, xmax = end, ymin = 0, ymax = 1, fill = kind),
            colour = SURF, linewidth = 0.4) +
  scale_fill_manual(values = fills, guide = "none") +
  geom_text(aes(mid, 0.5, label = lab), size = 2.6, colour = INK) +
  geom_text(aes(mid, -0.1, label = dur), size = 2.3, colour = INK2, vjust = 1,
            lineheight = 0.9) +
  annotate("text", x = 6.7, y = 1.15, hjust = 1, vjust = 0, size = 2.4, colour = MUTED,
           label = "one congruent and one incongruent trial per direction, random order") +
  scale_x_continuous(limits = c(-0.05, 6.75), breaks = c(0, 0.8, 1.8, 6.7),
                     labels = c("0", "0.8", "1.8", "6.7 s"), expand = c(0, 0)) +
  scale_y_continuous(limits = c(-0.75, 1.45), expand = c(0, 0)) +
  labs(title = "C   One Flanker trial (mean jitter shown)", x = NULL, y = NULL) +
  theme_ml(10) +
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(), axis.text.y = element_blank(),
        axis.ticks.y = element_blank(), axis.line = element_blank(),
        axis.ticks.x = element_line(colour = AXIS))

## ---- assemble ---------------------------------------------------------------
fig <- pA / (pB | pC) + plot_layout(heights = c(1.25, 1)) &
  theme(plot.background = element_rect(fill = SURF, colour = NA))
out <- file.path(ROOT, "figures", "Figure_task")
ggsave(paste0(out, ".png"), fig, width = 7.8, height = 5.6, dpi = 400, bg = SURF)
ggsave(paste0(out, ".pdf"), fig, width = 7.8, height = 5.6, bg = SURF)
cat("wrote", out, ".png/.pdf\n")
