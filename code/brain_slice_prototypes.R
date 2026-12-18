#!/usr/bin/env Rscript
# =============================================================================
# brain_slice_prototypes.R — design options for presenting brain results.
#
# Prototyped on the H2 map (Analytic > Decentered), which is the hard case: five
# named clusters across insula, operculum, occipital cortex and thalamus. If a
# layout works here it will work for the sparser maps.
#
# Two changes from the previous montage style, both requested:
#   1. NO BLACK BACKGROUND. Out-of-brain voxels are set to NA so they take the
#      panel fill (white), rather than rendering as a black frame.
#   2. FEWER, LABELLED SLICES instead of a wide array of unlabelled axials —
#      region names annotated directly, so the reader is not decoding coordinates.
#
# Writes three variants to figures/prototype_brain_*.png for comparison.
# =============================================================================
suppressPackageStartupMessages({ library(RNifti); library(ggplot2); library(data.table) })
ROOT <- Sys.getenv("MINDLOCK_ROOT", unset = "/media/normega/BigStore/Mindlock")
source(file.path(ROOT, "code", "palette.R"))
FIGD <- file.path(ROOT, "figures")

## ---- data -------------------------------------------------------------------
bg   <- readNifti(file.path(ROOT, "figures", "figdata", "A", "std_brain.nii.gz"))
corp <- readNifti(file.path(ROOT, "group", "A", "H2_DecVsAnal", "H2_DecVsAnal_tfce_corrp_tstat2.nii.gz"))
tst  <- readNifti(file.path(ROOT, "group", "A", "H2_DecVsAnal", "H2_DecVsAnal_tstat2.nii.gz"))
hdr  <- niftiHeader(corp)
source(file.path(ROOT, "code", "corrp_threshold.R"))
sig  <- corp > corrp_thr()

# voxel index <-> mm, via the sform (diagonal on this grid)
i2x <- function(i) hdr$srow_x[1]*(i-1) + hdr$srow_x[4]
i2y <- function(j) hdr$srow_y[2]*(j-1) + hdr$srow_y[4]
i2z <- function(k) hdr$srow_z[3]*(k-1) + hdr$srow_z[4]
x2i <- function(x) round((x - hdr$srow_x[4])/hdr$srow_x[1]) + 1
y2j <- function(y) round((y - hdr$srow_y[4])/hdr$srow_y[2]) + 1
z2k <- function(z) round((z - hdr$srow_z[4])/hdr$srow_z[3]) + 1

# brain background: 0 -> NA so it renders as the panel fill, not black
prep <- function(m) { m[m <= 0] <- NA; m / quantile(m, .99, na.rm = TRUE) }

## ---- slice extractors -------------------------------------------------------
ax <- function(k) {
  b <- prep(bg[, , k]); s <- sig[, , k]; t <- tst[, , k]
  data.table(u = rep(seq_len(nrow(b)), ncol(b)), v = rep(seq_len(ncol(b)), each = nrow(b)),
             bg = as.vector(b), sig = as.vector(s), t = as.vector(t))
}
sag <- function(i) {
  b <- prep(bg[i, , ]); s <- sig[i, , ]; t <- tst[i, , ]
  data.table(u = rep(seq_len(nrow(b)), ncol(b)), v = rep(seq_len(ncol(b)), each = nrow(b)),
             bg = as.vector(b), sig = as.vector(s), t = as.vector(t))
}
cor_ <- function(j) {
  b <- prep(bg[, j, ]); s <- sig[, j, ]; t <- tst[, j, ]
  data.table(u = rep(seq_len(nrow(b)), ncol(b)), v = rep(seq_len(ncol(b)), each = nrow(b)),
             bg = as.vector(b), sig = as.vector(s), t = as.vector(t))
}

# Colours are precomputed to hex and drawn with scale_fill_identity, so the brain
# and the overlay can use different ramps without needing a second fill scale.
grey_ramp <- colorRampPalette(c("#4A4844", BRAIN))(101)
hot_ramp  <- colorRampPalette(c(MAP_POS_LO, MAP_POS))(101)
brain_layers <- function(d) {
  d <- copy(d)
  d[, fill := NA_character_]
  d[!is.na(bg), fill := grey_ramp[1 + round(100 * pmin(pmax(bg, 0), 1))]]
  tr <- range(d[sig == TRUE, t], na.rm = TRUE)
  if (all(is.finite(tr)) && diff(tr) > 0)
    d[sig == TRUE, fill := hot_ramp[1 + round(100 * (t - tr[1]) / diff(tr))]]
  else d[sig == TRUE, fill := MAP_POS]
  list(geom_raster(data = d[!is.na(fill)], aes(u, v, fill = fill), show.legend = FALSE),
       scale_fill_identity(),
       coord_fixed(expand = FALSE))
}

## ---- Variant A: three orthogonal views through the primary peak -------------
pk <- c(-36, 8, 6)   # left insula, the strongest voxel in the map
mkA <- function(d, lab) ggplot() + brain_layers(d) + theme_brain() +
  labs(subtitle = lab)
gA <- gridExtra::arrangeGrob(
  mkA(ax(z2k(pk[3])),  sprintf("axial  z = %+d", pk[3])),
  mkA(cor_(y2j(pk[2])), sprintf("coronal  y = %+d", pk[2])),
  mkA(sag(x2i(pk[1])),  sprintf("sagittal  x = %+d", pk[1])),
  ncol = 3, top = grid::textGrob(
    "A   Three orthogonal views through the primary peak (left insula, -36 8 6)",
    gp = grid::gpar(fontface = "bold", fontsize = 12, fontfamily = "sans"), hjust = 0, x = 0.01))
ggsave(file.path(FIGD, "prototype_brain_A.png"), gA, width = 11, height = 4.2, dpi = 150, bg = SURF)

## ---- Variant B: two labelled axials, regions named on the image -------------
labs_z6 <- data.table(
  x = c(-36,  44,  -4,   2),
  y = c(  8,  12, -16, -88),
  lab = c("L insula /\noperculum", "R frontal\noperculum", "L thalamus", "occipital"))
labs_z34 <- data.table(x = 34, y = -28, lab = "R supramarginal")

mkB <- function(k, L, ttl) {
  d <- ax(k)
  L2 <- copy(L)[, `:=`(u = x2i(x), v = y2j(y))]
  ggplot() + brain_layers(d) +
    geom_point(data = L2, aes(u, v), shape = 21, size = 2.6, stroke = .8,
               colour = INK, fill = NA) +
    ggrepel::geom_text_repel(data = L2, aes(u, v, label = lab), size = 3.1,
                             colour = INK, fontface = "bold", lineheight = .95,
                             box.padding = .5, min.segment.length = 0,
                             segment.colour = INK, segment.size = .3, seed = 1) +
    theme_brain() + labs(subtitle = ttl)
}
gB <- gridExtra::arrangeGrob(
  mkB(z2k(6),  labs_z6,  "z = +6   insula, operculum, thalamus, occipital"),
  mkB(z2k(34), labs_z34, "z = +34   supramarginal"),
  ncol = 2, top = grid::textGrob(
    "B   Two axial slices, regions labelled directly on the image",
    gp = grid::gpar(fontface = "bold", fontsize = 12, fontfamily = "sans"), hjust = 0, x = 0.01))
ggsave(file.path(FIGD, "prototype_brain_B.png"), gB, width = 10, height = 5.6, dpi = 150, bg = SURF)

## ---- Variant C: one large labelled axial + one sagittal ---------------------
gC <- gridExtra::arrangeGrob(
  mkB(z2k(6), labs_z6, "axial  z = +6"),
  mkA(sag(x2i(-36)), "sagittal  x = -36   (through the insula peak)"),
  ncol = 2, widths = c(1.25, 1), top = grid::textGrob(
    "C   One labelled axial carrying most of the result, plus a sagittal for depth",
    gp = grid::gpar(fontface = "bold", fontsize = 12, fontfamily = "sans"), hjust = 0, x = 0.01))
ggsave(file.path(FIGD, "prototype_brain_C.png"), gC, width = 10, height = 5.2, dpi = 150, bg = SURF)

cat("wrote figures/prototype_brain_{A,B,C}.png\n")
