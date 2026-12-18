#!/usr/bin/env Rscript
# make_fig2_h1.R — Figure 2: what H1 actually shows.
#
#   Rscript code/make_fig2_h1.R [variant]        # default A
#
# WHY THIS REPLACES THE OLD FIGURE 2. The previous version drew both H1 directions as
# co-equal overlays, hot and cool, on the same montage. That is no longer an honest summary:
# Neutral > Suicide is large, cortical and stable under every sensitivity model, whereas
# Suicide > Neutral is white-matter-dominated and disappears entirely under a white-matter
# nuisance regressor. Drawing them side by side implies a parity the analyses do not support,
# and a caption saying otherwise does not undo what the picture asserts.
#
# So the figure separates them. Panel A shows the direction that carries H1. Panels B and C
# show what happens to the other direction across first-level models — which is the finding,
# rather than a caveat about it.
#
# Panel C's reference line is the analysis mask's own white-matter fraction (31.0%). Without
# it "64.4% white matter" is a number with no scale; against it, the registered model's map
# is twice as white-matter-heavy as the search volume, and model B's is much closer to it.
#
# Numbers are parsed from group/model_compare.txt so the figure cannot drift from the table
# in the manuscript.
#
# Reads : figures/figdata/<V>/{std_brain,H1_neg_t}.nii.gz, group/model_compare.txt
# Writes: figures/Figure2_H1.png     (overwrites the old dual-direction render)
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(cowplot)
})
ROOT <- Sys.getenv("MINDLOCK_ROOT", unset = "/media/normega/BigStore/Mindlock")
source(file.path(ROOT, "code", "fig_brain.R"))
V   <- (\(a) if (length(a)) a[1] else "A")(commandArgs(trailingOnly = TRUE))
FD  <- file.path(ROOT, "figures", "figdata", V)
# Variant goes in the filename. Without it, running this for variant B silently overwrote the
# variant A figure, which is how a superseded pair (Figure2_H1_{A,B}.png) came to sit in the
# figures directory at N = 55 with nothing able to regenerate them.
OUT <- file.path(ROOT, "figures",
                 if (identical(V, "A")) "Figure2_H1.png" else sprintf("Figure2_H1_%s.png", V))
BASE_WM <- 31.0     # white-matter fraction of the analysis mask itself

## ---- parse the three-model table ----------------------------------------------
ln <- readLines(file.path(ROOT, "group", "model_compare.txt"))
hdr <- grep("^(REGISTERED|MODEL [BC])", ln)
mods <- c("Registered", "Model B\n(+ derivatives)", "Model C\n(+ white matter)")
rows <- list()
for (i in seq_along(hdr)) {
  blk <- ln[hdr[i]:(if (i < length(hdr)) hdr[i + 1] - 1 else length(ln))]
  l <- grep("H1  Suicide > Neutral", blk, value = TRUE)[1]
  vox <- as.numeric(sub(".*?([0-9]+) vox.*", "\\1", l))
  wm  <- if (grepl("WM", l)) as.numeric(sub(".*WM\\s+([0-9.]+)%.*", "\\1", l)) else NA_real_
  rows[[i]] <- data.table(model = factor(mods[i], levels = mods), vox = vox, wm = wm)
}
M <- rbindlist(rows)
stopifnot(nrow(M) == 3)
cat("parsed:\n"); print(M)

## ---- panel A: the direction that carries H1 -----------------------------------
ctx <- brain_ctx(file.path(FD, "std_brain.nii.gz"),
                 overlays = list(neg = file.path(FD, "H1_neg_t.nii.gz")))
ln_lim <- ov_limits(ctx, "neg")
ks <- slices_spanning(ctx, overlay = "neg", n = 4)
seen <- character()
mk <- function(i) {
  d <- slice_dt(ctx, "axial", ks[i], paint = list(neg = list(lims = ln_lim, ramp = ramp_neg)))
  L <- slice_region_labels(ctx, "neg", ks[i], n = 2, min_sep_mm = 24, min_local = 15,
                           exclude = seen)
  if (nrow(L)) { seen <<- c(seen, L$lab); L <- cbind(L, uv_of(ctx, d, "axial", L$x, L$y, L$z)) }
  # Force identical panel extents. slice_dt() drops out-of-brain voxels, so each slice
  # otherwise fits to its own data range and coord_fixed renders the panels at different
  # sizes — which reads as a zoom difference between slices that does not exist.
  brain_panel(d, labels = if (nrow(L)) L else NULL, lr = TRUE,
              title = z_label(ctx$i2z(ks[i])), base = 9) +
    coord_fixed(xlim = c(1, diff(ctx$box$x) + 1), ylim = c(1, diff(ctx$box$y) + 1),
                expand = FALSE)
}
brains <- montage_row(lapply(seq_along(ks), mk))
cbar <- plot_grid(NULL, cbar_panel(ln_lim, ramp_neg, "t   Neutral > Suicide"), NULL,
                  nrow = 1, rel_widths = c(1, 1.4, 1))
pA <- plot_grid(
  ggdraw() + draw_label("A   Neutral > Suicide — the direction that carries H1",
                        fontface = "bold", size = 11, x = 0, hjust = 0, colour = INK),
  brains, cbar, ncol = 1, rel_heights = c(0.12, 1, 0.17))

## ---- panels B and C: the other direction, across models ------------------------
lab_vox <- function(v) ifelse(v == 0, "0\n(n.s.)", format(v, big.mark = ","))
pB <- ggplot(M, aes(model, vox)) +
  geom_col(fill = MAP_POS, width = .62, alpha = .9) +
  geom_text(aes(label = lab_vox(vox)), vjust = -0.35, size = 3, colour = INK,
            lineheight = .9) +
  scale_y_continuous("significant voxels", limits = c(0, max(M$vox) * 1.28),
                     expand = c(0, 0)) +
  labs(title = "B   Suicide > Neutral: extent", x = NULL) +
  theme_ml(10) + theme(plot.title = element_text(face = "bold", size = 11, colour = INK),
                       axis.text.x = element_text(size = 8))

MC <- M[!is.na(wm)]
pC <- ggplot(MC, aes(model, wm)) +
  geom_hline(yintercept = BASE_WM, colour = INK2, linetype = "22", linewidth = .45) +
  annotate("text", x = 0.58, y = BASE_WM + 3.2, hjust = 0, size = 2.6, colour = INK2,
           label = sprintf("analysis mask: %.1f%%", BASE_WM)) +
  geom_col(fill = MAP_POS, width = .62, alpha = .9) +
  geom_text(aes(label = sprintf("%.1f%%", wm)), vjust = -0.4, size = 3, colour = INK) +
  scale_y_continuous("white matter (%)", limits = c(0, 78), expand = c(0, 0)) +
  scale_x_discrete(drop = FALSE) +
  # An empty slot would read as missing data rather than as "there was nothing to measure".
  annotate("text", x = 3, y = 3, label = "no suprathreshold\nvoxels to characterise",
           size = 2.5, colour = MUTED, lineheight = 1.1, vjust = 0) +
  labs(title = "C   Suicide > Neutral: tissue", x = NULL) +
  theme_ml(10) + theme(plot.title = element_text(face = "bold", size = 11, colour = INK),
                       axis.text.x = element_text(size = 8))

ttl <- ggdraw() + draw_label(
  "Figure 2   H1 has one robust direction, and one that does not survive a white-matter control",
  fontface = "bold", size = 12, x = 0, hjust = 0, colour = INK)
note <- ggdraw() + draw_label(paste0(
  "One-sample TFCE, p_corr < .05, 5000 permutations, N = 55, Variant A. ",
  "(A) Neutral > Suicide: 6,393 voxels, peak t = 10.6 in\nprecuneus, 78.8% cortical; it holds ",
  "under both sensitivity models (5,962 under Model B, 8,967 under the white-matter\ncontrol). ",
  "Labels name regions visible on each panel, not ",
  "separate\nclusters. (B, C) Suicide > Neutral: adding a temporal derivative on every task ",
  "EV increases its extent while HALVING its\nwhite-matter fraction, so part of that ",
  "dominance was a timing artefact; adding the mean white-matter timeseries as a\nconfound ",
  "removes the effect entirely (best p_corr = .082). Model C cannot show whether the removed ",
  "signal was neural — that\nregressor is itself task-locked — which is why both models were ",
  "specified as a pair."),
  size = 7.5, x = 0, hjust = 0, colour = MUTED, lineheight = 1.25)

# No embedded title or note (journal rule, as for the main figures): the supplement's
# figure legend carries the explanation, so numbers live in one place.
final <- plot_grid(pA, plot_grid(pB, pC, nrow = 1), ncol = 1,
                   rel_heights = c(1, 0.72)) +
  theme(plot.background = element_rect(fill = SURF, colour = NA))
ggsave(OUT, final, width = 8.2, height = 6.6, dpi = 400, bg = SURF)
cat(sprintf("SAVED %s\n  slices z = %s\n", OUT,
            paste(vapply(ks, \(k) sprintf("%+d", round(ctx$i2z(k))), ""), collapse = ", ")))
