#!/usr/bin/env Rscript
# =============================================================================
# make_fig2_maineffects.R — Figure 2 for the Molecular Psychiatry draft:
# the two main effects, content over frame.
#
#   Rscript code/make_fig2_maineffects.R [variant]        # default A
#
# NO EMBEDDED TITLE OR NOTE. Everything explanatory lives in the manuscript's figure
# legend, per the journal's production requirements and the project's own rule. The only
# text drawn here is what the picture cannot carry otherwise: panel letters, slice
# positions, hemisphere markers, region labels and colourbar scales.
#
# NO MODEL COMPARISON. Registered model only. The three-model comparison lives in
# Supplement S2 and appears in no main-text figure.
#
# COLOUR. Panel A is one direction of a CONTENT contrast, so it uses the MAP_* ramp —
# palette.R's documented exception, where hue encodes sign of effect rather than
# condition. Panel B contrasts the two cognitive MODES, so it uses the reserved mode
# hues. The two panels therefore mean different things by colour, which is why they carry
# separate colourbars.
#
# Reads : figures/figdata/<V>/{std_brain,H1_neg_t,Frame_anal_t,Frame_dec_t}.nii.gz
# Writes: figures/Figure2_maineffects.png
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(cowplot) })
ROOT <- Sys.getenv("MINDLOCK_ROOT", unset = "/media/normega/BigStore/Mindlock")
source(file.path(ROOT, "code", "fig_brain.R"))
V   <- (\(a) if (length(a)) a[1] else "A")(commandArgs(trailingOnly = TRUE))
FD  <- file.path(ROOT, "figures", "figdata", V)
OUT <- file.path(ROOT, "figures", "Figure2_maineffects.png")

## ---- panel A: content main effect, Neutral > Suicide --------------------------
ctxA <- brain_ctx(file.path(FD, "std_brain.nii.gz"),
                  overlays = list(neg = file.path(FD, "H1_neg_t.nii.gz")))
limA <- ov_limits(ctxA, "neg")
ksA  <- slices_spanning(ctxA, overlay = "neg", n = 4)
seenA <- character()
mkA <- function(i) {
  d <- slice_dt(ctxA, "axial", ksA[i], paint = list(neg = list(lims = limA, ramp = ramp_neg)))
  L <- slice_region_labels(ctxA, "neg", ksA[i], n = 2, min_sep_mm = 24, min_local = 15,
                           exclude = seenA)
  if (nrow(L)) { seenA <<- c(seenA, L$lab); L <- cbind(L, uv_of(ctxA, d, "axial", L$x, L$y, L$z)) }
  brain_panel(d, labels = if (nrow(L)) L else NULL, lr = TRUE,
              title = z_label(ctxA$i2z(ksA[i])), base = 9) +
    coord_fixed(xlim = c(1, diff(ctxA$box$x) + 1), ylim = c(1, diff(ctxA$box$y) + 1),
                expand = FALSE)
}
inset <- function(p, w = 2.6) plot_grid(NULL, p, NULL, nrow = 1, rel_widths = c(1, w, 1))
pA <- plot_grid(
  ggdraw() + draw_label("A", fontface = "bold", size = 12, x = 0.005, hjust = 0, colour = INK),
  montage_row(lapply(seq_along(ksA), mkA)),
  inset(cbar_panel(limA, ramp_neg, "t   Neutral > Suicide", base = 8), 2.2),
  ncol = 1, rel_heights = c(0.10, 1, 0.20))

## ---- panel B: frame main effect, both directions -------------------------------
ctxB <- brain_ctx(file.path(FD, "std_brain.nii.gz"),
                  overlays = list(anal = file.path(FD, "Frame_anal_t.nii.gz"),
                                  dec  = file.path(FD, "Frame_dec_t.nii.gz")))
limAn <- ov_limits(ctxB, "anal"); limDe <- ov_limits(ctxB, "dec")
ramp_dec  <- colorRampPalette(c("#FFE0B8", MODE_ORANGE))(101)
ramp_anal <- colorRampPalette(c("#C4E2FF", MODE_BLUE))(101)
# Slices span the DECENTERED map: it is 9x smaller than the analytic one and would
# otherwise be sampled where it has nothing to show. qlim trims a thin inferior tail.
ksB <- slices_spanning(ctxB, overlay = "dec", n = 4, qlim = c(.12, .96))
seenB <- character()
mkB <- function(i) {
  d <- slice_dt(ctxB, "axial", ksB[i],
                paint = list(anal = list(lims = limAn, ramp = ramp_anal),
                             dec  = list(lims = limDe, ramp = ramp_dec)))
  L <- slice_region_labels(ctxB, "dec", ksB[i], n = 2, min_sep_mm = 26, min_local = 15,
                           exclude = seenB)
  if (nrow(L)) { seenB <<- c(seenB, L$lab); L <- cbind(L, uv_of(ctxB, d, "axial", L$x, L$y, L$z)) }
  brain_panel(d, labels = if (nrow(L)) L else NULL, lr = TRUE,
              title = z_label(ctxB$i2z(ksB[i])), base = 9) +
    coord_fixed(xlim = c(1, diff(ctxB$box$x) + 1), ylim = c(1, diff(ctxB$box$y) + 1),
                expand = FALSE)
}
pB <- plot_grid(
  ggdraw() + draw_label("B", fontface = "bold", size = 12, x = 0.005, hjust = 0, colour = INK),
  montage_row(lapply(seq_along(ksB), mkB)),
  plot_grid(inset(cbar_panel(limDe, ramp_dec,  "t   Decentered > Analytic", base = 8)),
            inset(cbar_panel(limAn, ramp_anal, "t   Analytic > Decentered", base = 8)), nrow = 1),
  ncol = 1, rel_heights = c(0.10, 1, 0.20))

final <- plot_grid(pA, pB, ncol = 1, rel_heights = c(1, 1)) +
  theme(plot.background = element_rect(fill = SURF, colour = NA))
ggsave(OUT, final, width = 7.4, height = 6.6, dpi = 400, bg = SURF)
cat(sprintf("SAVED %s\n  A slices z = %s\n  B slices z = %s\n", OUT,
            paste(vapply(ksA, \(k) sprintf("%+d", round(ctxA$i2z(k))), ""), collapse = ", "),
            paste(vapply(ksB, \(k) sprintf("%+d", round(ctxB$i2z(k))), ""), collapse = ", ")))
