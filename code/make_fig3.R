#!/usr/bin/env Rscript
# =============================================================================
# make_fig3.R — Figure 3 (H2): mode x content interaction.
#
#   Rscript code/make_fig3.R [variant]        # default A (the primary)
#
# Panels
#   A  labelled axial slices, Analytic > Decentered reactivity (TFCE pcorr<.05)
#   B  the 2x2 condition means in the H2 cluster
#   C  reactivity (Suicide - Neutral) by mode
#
# Replaces make_fig3.py. Two substantive changes, not just a language port:
#
#   1. HUE NOW OBEYS palette.R. The Python had Analytic = #c0392b (red) and
#      Decentered = #2471a3 (blue) in panels B/C — blue meaning Decentered, the
#      opposite of the mapping locked for the behavioural figures, where blue is
#      Analytic. A reader moving from Figure 1 to Figure 3 would have read the
#      crossover backwards. Analytic is MODE_BLUE and Decentered is MODE_ORANGE
#      here, as everywhere else.
#   2. PANEL A IS LABELLED, NOT A LADDER. The Python drew six fixed axials
#      (z = -12..28) with no region names, so the reader decoded coordinates. Now
#      the slices and their labels are both derived from the cluster table, which
#      also means this script survives the maps changing under it.
#
# Inputs come from prep_figdata.sh (maps, ROI extracts) and cluster_tables.sh
# (slice choice + labels). Neither is regenerated here.
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(cowplot) })

ROOT <- Sys.getenv("MINDLOCK_ROOT", unset = "/media/normega/BigStore/Mindlock")
source(file.path(ROOT, "code", "fig_brain.R"))

V    <- (\(a) if (length(a)) a[1] else "A")(commandArgs(trailingOnly = TRUE))
FD   <- file.path(ROOT, "figures", "figdata", V)
ROI  <- file.path(FD, "roi")
CTAB <- file.path(ROOT, "group", sprintf("clustertables_%s.txt", V))
OUT  <- file.path(ROOT, "figures", sprintf("Figure3_H2_%s.png", V))

for (p in c(file.path(FD, "std_brain.nii.gz"), file.path(FD, "H2_sig_t.nii.gz"), CTAB))
  if (!file.exists(p)) stop("missing input: ", p,
                            "\n  run: bash code/prep_figdata.sh ", V,
                            " && bash code/cluster_tables.sh ", V)

## ---- panel A: labelled axials ----------------------------------------------
ctx  <- brain_ctx(file.path(FD, "std_brain.nii.gz"),
                  overlays = list(t = file.path(FD, "H2_sig_t.nii.gz")))
# lmax = TRUE: on the corrected confounds H2 is ONE 26 519-voxel cluster, so
# cluster rows alone name a single peak and leave the rest of the map anonymous.
# The local maxima recover, inside that cluster, the regions that were separate
# clusters before the fix. See cluster_tables.sh for why this is not a re-threshold.
clus <- read_cluster_table(CTAB, "H2  Analytic > Decentered", lmax = TRUE)

# Wording only — the positions stay derived. Keys are the labels short_label()
# produces; an unmatched key is silently ignored, so a stale override degrades to
# the atlas wording rather than mislabelling anything.
RENAME <- c(
  "L insula"            = "L insula /\noperculum",
  "L frontal operculum" = "L frontal\noperculum",
  "R frontal operculum" = "R frontal\noperculum",
  "L superior parietal lobule" = "L superior\nparietal lobule",
  "R temporal occipital fusiform" = "R temporal\noccipital fusiform",
  "L intracalcarine"    = "occipital\n(intracalcarine)",
  "R intracalcarine"    = "occipital\n(intracalcarine)",
  "intracalcarine"      = "occipital\n(intracalcarine)",
  "L lateral occipital" = "L lateral\noccipital",
  "R lateral occipital" = "R lateral\noccipital",
  "R occipital pole"    = "R occipital\npole",
  "L postcentral"       = "L post-\ncentral",
  "R postcentral"       = "R post-\ncentral")

# "cover", not "span": panel A exists to NAME the regions, so its slices sit on
# cluster peaks. Spanning the map's full z extent instead (-17 to +65) puts every
# panel between peaks, which forces labels to migrate away from the cluster they
# name — see attach_labels(). Extent is carried by the cluster table, not here.
sel <- pick_slices(ctx, clus, overlay = "t", layout = "cover", n = 3, kmin = 40,
                   rename = RENAME)

# A slice can show a lot of the map and still carry almost no cluster peak: at
# z = +31 every blob belongs to a cluster peaking near z = +4 and named there, so
# the panel gets one label for its own 56-voxel cluster and nothing for the rest.
# Top such panels up from the slice's own local maxima, excluding regions named
# anywhere else so nothing repeats. Two labelling schemes in one figure — the
# caption must distinguish corrected cluster peaks from regions merely shown.
TOPUP <- 3L   # panels with fewer than this many labels get topped up, to PER_PANEL
PER_PANEL <- 4L
used <- unique(short_label(clus$ho, clus$x))
for (i in seq_along(sel$labels)) {
  L <- sel$labels[[i]]
  if (nrow(L) >= TOPUP) next
  extra <- slice_region_labels(ctx, "t", sel$k[i], n = PER_PANEL - nrow(L),
                               exclude = used, avoid = L[, .(x, y)])
  if (!nrow(extra)) next
  j <- match(extra$lab, names(RENAME))
  extra[!is.na(j), lab := unname(RENAME[j[!is.na(j)]])]
  sel$labels[[i]] <- rbind(L, extra, fill = TRUE)
}

# One scale for every panel and the bar, over the whole map rather than the shown
# slices, so the scale stays comparable if the slice set changes.
#
# The bar's top is NOT the peak t in the cluster table: cluster_tables.sh resamples
# to FSL's MNI152 2 mm with trilinear interpolation before reading peaks, which
# smooths them down (H2 reads 5.29 there, 6.11 on this grid). Quote the table in
# the manuscript; the bar describes the displayed map.
lims <- ov_limits(ctx, "t")

mk <- function(i) {
  d <- slice_dt(ctx, "axial", sel$k[i],
                paint = list(t = list(lims = lims, ramp = ramp_pos)))
  L <- copy(sel$labels[[i]])
  if (nrow(L)) L <- cbind(L, uv_of(ctx, d, "axial", L$x, L$y, L$z))
  # L/R on every panel, not just the first: the old Python marked only the
  # leftmost, which leaves a reader checking a lateralised claim on a later slice
  # to carry the convention across the montage from memory.
  brain_panel(d, labels = if (nrow(L)) L else NULL, lr = TRUE,
              title = z_label(sel$z[i]), base = 10)
}
# The leading spacer keeps the montage clear of the "A" panel label, which
# otherwise lands on the first slice's z caption.
brains <- plot_grid(NULL, montage_row(lapply(seq_along(sel$k), mk)),
                    nrow = 1, rel_widths = c(0.035, 1))

bar <- cbar_panel(lims, ramp_pos, "t   mode × content interaction", horizontal = TRUE)
panelA <- plot_grid(brains,
                    plot_grid(NULL, bar, NULL, nrow = 1, rel_widths = c(1, 1.1, 1)),
                    ncol = 1, rel_heights = c(1, 0.17))

## ---- panels B and C: the ROI effect ----------------------------------------
# c5/c6 = Decentered Neutral/Suicide, c7/c8 = Analytic Neutral/Suicide,
# c3/c4 = Decentered/Analytic reactivity. Order is prep_figdata.sh's.
g   <- function(n) scan(file.path(ROI, paste0(n, ".txt")), quiet = TRUE)
cc  <- setNames(lapply(sprintf("H2roi_c%d", c(3:8)), g), paste0("c", 3:8))
n   <- unique(lengths(cc))
if (length(n) != 1) stop("ROI extracts differ in length: ", paste(lengths(cc), collapse = ", "))
se  <- function(v) sd(v) / sqrt(length(v))

# Panel B centres each participant's four cells on that participant's own mean. The cell
# estimates are relative to an implicit baseline of ~4.5 s fixation per block, so all four sit
# below zero in this territory, which a clinical reader takes as "deactivation". Centring
# removes that uninterpretable offset and leaves every between-condition difference, and hence
# the interaction, unchanged; error bars are then within-participant (Cousineau) SEs.
pm  <- (cc$c5 + cc$c6 + cc$c7 + cc$c8) / 4
ctr <- function(v) v - pm
cells <- rbindlist(list(
  data.table(mode = "Decentered", content = "Neutral", v = list(ctr(cc$c5))),
  data.table(mode = "Decentered", content = "Suicide", v = list(ctr(cc$c6))),
  data.table(mode = "Analytic",   content = "Neutral", v = list(ctr(cc$c7))),
  data.table(mode = "Analytic",   content = "Suicide", v = list(ctr(cc$c8)))))
cells[, `:=`(m = vapply(v, mean, 0), s = vapply(v, se, 0), v = NULL)]
cells[, `:=`(mode    = factor(mode, levels = c("Analytic", "Decentered")),
             content = factor(content, levels = c("Neutral", "Suicide")))]

react <- data.table(mode = factor(c("Analytic", "Decentered"),
                                  levels = c("Analytic", "Decentered")),
                    m = c(mean(cc$c4), mean(cc$c3)),
                    s = c(se(cc$c4),   se(cc$c3)))

panelB <- ggplot(cells, aes(content, m, colour = mode, group = mode)) +
  geom_line(linewidth = 1.0) +
  geom_errorbar(aes(ymin = m - s, ymax = m + s), width = .10, linewidth = .5) +
  geom_point(aes(shape = mode), size = 2.6, fill = SURF, stroke = .9) +
  scale_colour_manual(values = MODE_PAL) +
  scale_shape_manual(values = c(Analytic = 21, Decentered = 24)) +
  geom_hline(yintercept = 0, colour = INK2, linewidth = .3, linetype = "dashed") +
  labs(x = NULL, y = "Response relative to own mean") +
  theme_ml() + theme(legend.margin = margin(b = -4))

panelC <- ggplot(react, aes(mode, m, fill = mode)) +
  geom_hline(yintercept = 0, colour = INK2, linewidth = .4) +
  geom_col(width = .58) +
  geom_errorbar(aes(ymin = m - s, ymax = m + s), width = .14, linewidth = .5,
                colour = INK2) +
  scale_fill_manual(values = MODE_PAL, guide = "none") +
  labs(x = NULL, y = "Reactivity (Suicide − Neutral)") +
  theme_ml()

## ---- compose ----------------------------------------------------------------
fig <- plot_grid(
  panelA,
  plot_grid(panelB, panelC, nrow = 1, labels = c("B", "C"),
            label_fontface = "bold", label_size = 12, hjust = 0),
  ncol = 1, rel_heights = c(0.92, 1), labels = c("A", ""),
  label_fontface = "bold", label_size = 12, hjust = 0)

# NO EMBEDDED TITLE OR NOTE. Everything explanatory belongs in the manuscript's figure
# legend: journals typeset legends themselves, and text baked into the image cannot be
# edited, translated or made accessible. Only what the picture cannot carry otherwise --
# panel letters, axis labels, slice positions, colourbar scales -- is drawn here.
final <- plot_grid(fig, ncol = 1) +
  theme(plot.background = element_rect(fill = SURF, colour = NA))

ggsave(OUT, final, width = 7.6, height = 6.4, dpi = 400, bg = SURF)

cat(sprintf("SAVED %s\n  slices z = %s  |  t scale %.2f-%.2f  |  n = %d\n",
            OUT, paste(sprintf("%+d", round(sel$z)), collapse = ", "),
            lims[1], lims[2], n))
for (i in seq_along(sel$k))
  cat(sprintf("  z=%+3d  %s\n", round(sel$z[i]),
              if (nrow(sel$labels[[i]]))
                paste(sprintf("%s (k=%d)", gsub("\n", " ", sel$labels[[i]]$lab),
                              sel$labels[[i]]$k), collapse = ", ") else "-"))
if (nrow(sel$dropped))
  cat("  NOT LABELLED (peak >8 mm from every shown slice): ",
      paste(sprintf("%s k=%d z=%+d", gsub("\n", " ", sel$dropped$lab),
                    sel$dropped$k, sel$dropped$z), collapse = "; "), "\n", sep = "")
