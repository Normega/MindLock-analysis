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
# COLOUR. Panel A is a CONTENT contrast, both directions, so it uses the MAP_* ramps —
# palette.R's documented exception, where hue encodes sign of effect rather than
# condition: warm = Suicide > Neutral, cool = Neutral > Suicide. Panel B contrasts the two cognitive MODES, so it uses the reserved mode
# hues. The two panels therefore mean different things by colour, which is why they carry
# separate colourbars.
#
# Reads : figures/figdata/<V>/{std_brain,H1_pos_t,H1_neg_t,Frame_anal_t,Frame_dec_t}.nii.gz
# Writes: figures/Figure2_maineffects.png
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(cowplot) })
ROOT <- Sys.getenv("MINDLOCK_ROOT", unset = "/media/normega/BigStore/Mindlock")
source(file.path(ROOT, "code", "fig_brain.R"))
V   <- (\(a) if (length(a)) a[1] else "A")(commandArgs(trailingOnly = TRUE))
FD  <- file.path(ROOT, "figures", "figdata", V)
OUT <- file.path(ROOT, "figures", "Figure2_maineffects.png")

## ---- panel A: content main effect, both directions ---------------------------
ctxA <- brain_ctx(file.path(FD, "std_brain.nii.gz"),
                  overlays = list(neg = file.path(FD, "H1_neg_t.nii.gz"),
                                  pos = file.path(FD, "H1_pos_t.nii.gz")))
limA  <- ov_limits(ctxA, "neg")
limAp <- ov_limits(ctxA, "pos")
# Slices span the union of the two directions, so the smaller Suicide > Neutral map is
# shown where it lies rather than only where the larger map happens to be.
ctxA$ov$any <- ctxA$ov$neg
ctxA$ov$any[ctxA$ov$pos != 0] <- 1
ksA  <- slices_spanning(ctxA, overlay = "any", n = 4)
seenA <- character()
mkA <- function(i) {
  d <- slice_dt(ctxA, "axial", ksA[i], paint = list(neg = list(lims = limA,  ramp = ramp_neg),
                                                    pos = list(lims = limAp, ramp = ramp_pos)))
  L <- slice_region_labels(ctxA, "neg", ksA[i], n = 2, min_sep_mm = 24, min_local = 15,
                           exclude = seenA)
  if (nrow(L)) { seenA <<- c(seenA, L$lab); L <- nudge(cbind(L, uv_of(ctxA, d, "axial", L$x, L$y, L$z)), ctxA$i2z(ksA[i])) }
  brain_panel(d, labels = if (nrow(L)) L else NULL, lr = TRUE,
              title = z_label(ctxA$i2z(ksA[i])), base = 9, halo = TRUE) +
    coord_fixed(xlim = c(1, diff(ctxA$box$x) + 1), ylim = c(1, diff(ctxA$box$y) + 1),
                expand = FALSE)
}
# Hand nudges (panel units = voxels) for labels the repel would otherwise leave on
# tissue: text pushed toward the empty margin beside the slice. Keyed "z:label". The
# repel keeps text inside the panel box, so labels also get a halo (brain_panel).
NUDGE <- list("60:R superior frontal" = c(-44, 34), "34:L supramarginal" = c(6, 30))
nudge <- function(L, z) {
  key <- paste0(round(z), ":", L$lab)
  L[, nx := vapply(key, \(k) if (is.null(NUDGE[[k]])) 0 else NUDGE[[k]][1], 0)]
  L[, ny := vapply(key, \(k) if (is.null(NUDGE[[k]])) 0 else NUDGE[[k]][2], 0)]
  L
}
inset <- function(p, w = 2.6) plot_grid(NULL, p, NULL, nrow = 1, rel_widths = c(1, w, 1))
pA <- plot_grid(
  ggdraw() + draw_label("A", fontface = "bold", size = 12, x = 0.005, hjust = 0, colour = INK),
  montage_row(lapply(seq_along(ksA), mkA)),
  plot_grid(inset(cbar_panel(limAp, ramp_pos, "t   Suicide > Neutral", base = 8)),
            inset(cbar_panel(limA,  ramp_neg, "t   Neutral > Suicide", base = 8)), nrow = 1),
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
  if (nrow(L)) { seenB <<- c(seenB, L$lab); L <- nudge(cbind(L, uv_of(ctxB, d, "axial", L$x, L$y, L$z)), ctxB$i2z(ksB[i])) }
  brain_panel(d, labels = if (nrow(L)) L else NULL, lr = TRUE,
              title = z_label(ctxB$i2z(ksB[i])), base = 9, halo = TRUE) +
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
