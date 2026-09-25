#!/usr/bin/env Rscript
# =============================================================================
# make_fig2.R — Figure 2 (H1): imagery reactivity, Suicide vs. Neutral.
#
#   Rscript code/make_fig2.R [variant]        # default A (the primary)
#
# Dual-direction axial montage: hot = Suicide > Neutral, cool = Neutral > Suicide.
# The two tails of one contrast, so they are disjoint by construction and can share
# a panel without ambiguity — a marker sitting on a warm blob names a positive
# cluster, on a cool blob a negative one.
#
# Replaces make_fig2.py. Changes beyond the language port:
#
#   1. REGIONS ARE NAMED. The Python drew six fixed axials (z = -8..52) with no
#      labels, leaving the reader to decode coordinates. Slices and labels now both
#      come from the cluster table, for both directions.
#   2. COLOURS COME FROM palette.R. The Python used its own four-stop "warm" and
#      "cool" ramps (#7a0403..#ffef5c, #08306b..#c6dbef) defined inline; those are
#      now the MAP_POS / MAP_NEG ramps every map in the project shares.
#   3. Consistent greyscale window and one scale per direction across all panels —
#      see fig_brain.R.
#
# The old TODO "colourblind-safe divergent scheme for the dual-direction map" is
# settled by construction: MAP_POS/MAP_NEG were chosen for CVD separation, and the
# two directions never overlap spatially anyway.
#
# Inputs from prep_figdata.sh and cluster_tables.sh; neither is regenerated here.
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(cowplot) })

ROOT <- Sys.getenv("MINDLOCK_ROOT", unset = "/media/normega/BigStore/Mindlock")
source(file.path(ROOT, "code", "fig_brain.R"))

V    <- (\(a) if (length(a)) a[1] else "A")(commandArgs(trailingOnly = TRUE))
FD   <- file.path(ROOT, "figures", "figdata", V)
CTAB <- file.path(ROOT, "group", sprintf("clustertables_%s.txt", V))
OUT  <- file.path(ROOT, "figures", sprintf("Figure2_H1_%s.png", V))

need <- c(file.path(FD, c("std_brain.nii.gz", "H1_pos_t.nii.gz", "H1_neg_t.nii.gz")), CTAB)
for (p in need)
  if (!file.exists(p)) stop("missing input: ", p,
                            "\n  run: bash code/prep_figdata.sh ", V,
                            " && bash code/cluster_tables.sh ", V)

ctx <- brain_ctx(file.path(FD, "std_brain.nii.gz"), overlays = list(
  pos = file.path(FD, "H1_pos_t.nii.gz"),
  neg = file.path(FD, "H1_neg_t.nii.gz")))

# A combined magnitude map, used ONLY to choose slices and to snap label anchors:
# slices_covering() and attach_labels() work off one overlay, and a slice should be
# chosen for carrying either direction. Nothing is ever painted from it.
ctx$ov$both <- pmax(ctx$ov$pos, ctx$ov$neg)

RENAME <- c(
  "R central opercular" = "R central\noperculum",
  "L central opercular" = "L central\noperculum",
  "R supramarginal"     = "R supra-\nmarginal",
  "L supramarginal"     = "L supra-\nmarginal",
  "L angular"           = "L angular",
  "R precentral"        = "R pre-\ncentral",
  "L precuneous"        = "L precuneus",
  "R precuneous"        = "R precuneus",
  "L lateral occipital" = "L lateral\noccipital",
  "R middle frontal"    = "R middle\nfrontal",
  "L cingulate"         = "L posterior\ncingulate",
  "R frontal pole"      = "R frontal\npole",
  "L frontal medial"    = "L medial\nfrontal")

# kmin = 100: H1 has a tail of 10-32 voxel clusters that would each claim a label
# without adding anything a reader can see at this scale.
pos <- cluster_labels(read_cluster_table(CTAB, "H1  Suicide > Neutral"),
                      kmin = 100, rename = RENAME)[, dir := "pos"]
neg <- cluster_labels(read_cluster_table(CTAB, "H1  Neutral > Suicide"),
                      kmin = 100, rename = RENAME)[, dir := "neg"]
cl  <- rbind(pos, neg)

ks  <- slices_covering(ctx, cl, overlay = "both", n = 4, sep = 3, ztol = 8)
at  <- attach_labels(ctx, cl, ks, overlay = "both", max_dz = 8, max_per = 2)

# One scale per direction, over the whole map. The tops are the maxima of the
# DISPLAYED maps, which run above the cluster table's peaks (the table resamples to
# MNI152 2 mm first, smoothing them: 4.70 vs 5.34 here). Quote the table, not the bar.
lp <- ov_limits(ctx, "pos"); ln <- ov_limits(ctx, "neg")

mk <- function(i) {
  d <- slice_dt(ctx, "axial", ks[i], paint = list(
    pos = list(lims = lp, ramp = ramp_pos),
    neg = list(lims = ln, ramp = ramp_neg)))
  L <- copy(at$labels[[i]])
  if (nrow(L)) L <- cbind(L, uv_of(ctx, d, "axial", L$x, L$y, L$z))
  brain_panel(d, labels = if (nrow(L)) L else NULL, lr = TRUE,
              title = z_label(ctx$i2z(ks[i])), base = 10)
}
brains <- plot_grid(NULL, montage_row(lapply(seq_along(ks), mk)),
                    nrow = 1, rel_widths = c(0.03, 1))

# Both bars sit ADJACENT IN THE CENTRE, deliberately not aligned with the panels.
# Spacing them one-per-panel reads as "left panel is hot, right panel is cool",
# which is wrong: every panel carries both directions.
bars <- plot_grid(
  NULL,
  cbar_panel(lp, ramp_pos, "t   Suicide > Neutral", horizontal = TRUE),
  NULL,
  cbar_panel(ln, ramp_neg, "t   Neutral > Suicide", horizontal = TRUE),
  NULL, nrow = 1, rel_widths = c(1.2, 1, 0.15, 1, 1.2))

title <- ggdraw() + draw_label(
  "H1   Imagery reactivity: Suicide vs. Neutral",
  fontface = "bold", size = 12, x = 0, hjust = 0, colour = INK)
note <- ggdraw() + draw_label(
  sprintf(paste0("Whole-brain TFCE, permutation FWE p_corr < .05 (5000 permutations).",
                 " Hot = Suicide > Neutral (%d voxels);\ncool = Neutral > Suicide (%d).",
                 " Both directions appear in every panel. Labels mark corrected cluster peaks."),
          sum(ctx$ov$pos != 0), sum(ctx$ov$neg != 0)),
  size = 7.5, x = 0, hjust = 0, colour = MUTED, lineheight = 1.2)

final <- plot_grid(title, brains, bars, note, ncol = 1,
                   rel_heights = c(0.10, 1, 0.15, 0.15)) +
  theme(plot.background = element_rect(fill = SURF, colour = NA))

ggsave(OUT, final, width = 7.0, height = 3.6, dpi = 400, bg = SURF)

cat(sprintf("SAVED %s\n  slices z = %s  |  pos t %.2f-%.2f  neg t %.2f-%.2f\n",
            OUT, paste(vapply(ks, function(k) sprintf("%+d", round(ctx$i2z(k))), ""),
                       collapse = ", "), lp[1], lp[2], ln[1], ln[2]))
for (i in seq_along(ks))
  cat(sprintf("  z=%+3d  %s\n", round(ctx$i2z(ks[i])),
              if (nrow(at$labels[[i]]))
                paste(sprintf("%s (k=%d)", gsub("\n", " ", at$labels[[i]]$lab),
                              at$labels[[i]]$k), collapse = ", ") else "-"))
if (nrow(at$dropped))
  cat("  NOT LABELLED: ", paste(sprintf("%s k=%d z=%+d", gsub("\n", " ", at$dropped$lab),
                                        at$dropped$k, at$dropped$z), collapse = "; "),
      "\n", sep = "")
