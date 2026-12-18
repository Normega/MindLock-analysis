#!/usr/bin/env Rscript
# =============================================================================
# make_h1_slices.R — supplementary H1 views.
#
#   Rscript code/make_h1_slices.R [variant]        # default A (the primary)
#
# Figure 2 (make_fig2.R) is the manuscript figure: three axials chosen to name as
# many clusters as possible. This script answers the two questions that figure is
# deliberately too compact to answer:
#
#   1. H1_axials_<V>.png    — an extended axial montage, so the reader can see the
#                             full inferior-to-superior extent rather than three
#                             slices chosen for label coverage.
#   2. H1_triplanar_<V>.png — axial + coronal + sagittal through the three loci
#                             that dominate H1 by size and by significance.
#
# THE THREE LOCI ARE DERIVED, NOT TYPED. They are read from FSL `cluster` run on
# the DISPLAY-GRID maps (figures/figdata/<V>/H1_{pos,neg}_t.nii.gz), picking:
#     - the largest cluster overall                    (= also the most significant)
#     - the largest Suicide > Neutral cluster
#     - the most significant Suicide > Neutral cluster
# Deriving them here rather than from group/clustertables_<V>.txt is deliberate:
# that table resamples to FSL's MNI152 2mm before querying the atlas, so its peaks
# are NLin6 coordinates a few mm off this 2009c display grid (see the note on
# read_cluster_table in fig_brain.R). A crosshair has to sit on the voxel it claims,
# so the coordinates printed here are the display grid's own — which also means they
# will not match the manuscript table to the millimetre, by design.
#
# Both figures share ONE colour scale per direction, computed over the whole volume,
# so panels are comparable within and across the two files (fig_brain.R rule 2).
#
# Inputs from prep_figdata.sh; nothing is regenerated here.
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(cowplot) })

ROOT <- Sys.getenv("MINDLOCK_ROOT", unset = "/media/normega/BigStore/Mindlock")
source(file.path(ROOT, "code", "fig_brain.R"))

V <- (\(a) if (length(a)) a[1] else "A")(commandArgs(trailingOnly = TRUE))

# MODEL=<B|C> renders the alternative first-level models instead of the registered
# one, from the dirs prep_figdata.sh and cluster_tables.sh write under the same
# convention. Unset, everything resolves exactly as before.
MODEL <- Sys.getenv("MODEL")
TAG   <- if (nzchar(MODEL)) sprintf("model%s_%s", MODEL, V) else V
FD    <- if (nzchar(MODEL)) {
           file.path(ROOT, "figures", "figdata", paste0("model", MODEL), V)
         } else file.path(ROOT, "figures", "figdata", V)
CTAB  <- file.path(ROOT, "group", sprintf("clustertables_%s.txt", TAG))
OUT_AX <- file.path(ROOT, "figures", sprintf("H1_axials_%s.png", TAG))
OUT_TP <- file.path(ROOT, "figures", sprintf("H1_triplanar_%s.png", TAG))
MLAB  <- if (nzchar(MODEL)) {
           sprintf("model %s, variant %s", MODEL, V)
         } else sprintf("variant %s", V)

need <- file.path(FD, c("std_brain.nii.gz", "H1_pos_t.nii.gz", "H1_neg_t.nii.gz"))
for (p in need)
  if (!file.exists(p)) stop("missing input: ", p, "\n  run: ",
                            if (nzchar(MODEL)) paste0("MODEL=", MODEL, " ") else "",
                            "bash code/prep_figdata.sh ", V)
if (!file.exists(CTAB)) stop("missing cluster table: ", CTAB, "\n  run: ",
                             if (nzchar(MODEL))
                               paste0("GROUPBASE=$PWD/group_model", MODEL, " ") else "",
                             "bash code/cluster_tables.sh ", V,
                             if (nzchar(MODEL)) paste0(" > ", CTAB) else "")

ctx <- brain_ctx(file.path(FD, "std_brain.nii.gz"), overlays = list(
  pos = file.path(FD, "H1_pos_t.nii.gz"),
  neg = file.path(FD, "H1_neg_t.nii.gz")))
ctx$ov$both <- pmax(ctx$ov$pos, ctx$ov$neg)   # slice choice only; never painted

# One scale per direction over the WHOLE volume, shared by both output files.
#
# SCALE_POS / SCALE_NEG ("lo,hi") pin the limits instead. REQUIRED when rendering
# two models for comparison: left to itself each run scales to its own maximum, so
# the same colour would mean t = 5.07 in one file and t = 5.52 in the other and the
# growth under model B would be invisible — the map that grew would simply be
# renormalised back to looking the same. Pass the union range to both runs.
fixed_lims <- function(env, fallback) {
  v <- Sys.getenv(env)
  if (!nzchar(v)) return(fallback)
  n <- as.numeric(strsplit(v, ",", fixed = TRUE)[[1]])
  if (length(n) != 2 || anyNA(n)) stop(env, ' must be "lo,hi", got: ', v)
  n
}
lp <- fixed_lims("SCALE_POS", ov_limits(ctx, "pos"))
ln <- fixed_lims("SCALE_NEG", ov_limits(ctx, "neg"))
PINNED <- nzchar(Sys.getenv("SCALE_POS")) || nzchar(Sys.getenv("SCALE_NEG"))
PIN_NOTE <- if (PINNED) paste0("\nColour scales are PINNED to a fixed range, not to this map's own maximum, so the panels are\ndirectly comparable with the other first-level model's figures.") else ""
# Caption row height tracks the caption's line count: PIN_NOTE adds two lines and
# at a fixed rel_height the text overruns the colourbar row above it.
note_h <- function(txt) 0.052 * (lengths(regmatches(txt, gregexpr("\n", txt))) + 1)

PAINT <- list(pos = list(lims = lp, ramp = ramp_pos),
              neg = list(lims = ln, ramp = ramp_neg))
npos <- sum(ctx$ov$pos != 0); nneg <- sum(ctx$ov$neg != 0)

## ---- clusters in the display grid -------------------------------------------
#' FSL `cluster` on a display-grid map -> data.table(k, t, x, y, z), largest first.
#' minextent matches nothing in the manuscript table; it only keeps specks out of
#' the locus selection below.
display_clusters <- function(path, minextent = 20) {
  # --minextent takes the =N form only; passed as two argv entries FSL silently
  # prints its usage banner instead of a table.
  txt <- suppressWarnings(system2("cluster",
    c("-i", shQuote(path), "-t", "0.0001", "--mm", paste0("--minextent=", minextent)),
    stdout = TRUE, stderr = FALSE))
  if (length(txt) < 2) stop("cluster returned nothing for ", path)
  d <- fread(text = paste(txt, collapse = "\n"))
  setnames(d, c("Voxels", "MAX", "MAX X (mm)", "MAX Y (mm)", "MAX Z (mm)"),
              c("k", "t", "x", "y", "z"))
  d[order(-k), .(k, t, x, y, z)]
}
cp <- display_clusters(file.path(FD, "H1_pos_t.nii.gz"))
cn <- display_clusters(file.path(FD, "H1_neg_t.nii.gz"))

## ---- figure 1: extended axial montage ---------------------------------------
# slices_spanning, NOT slices_covering. Covering optimises for naming clusters and
# on this map it converges to the same three slices Figure 2 already shows — which
# is the opposite of the point here. Spanning trades label coverage for an honest
# inferior-to-superior traverse.
#
# Labels therefore come from slice_region_labels (per-slice local maxima), not from
# cluster peaks: on a spanning montage most panels sit away from any peak, and
# attach_labels' deliberately tight max_dz would leave them bare. Per fig_brain.R,
# these name REGIONS SHOWN rather than independent clusters — the caption says so,
# and `exclude` carries forward so no region is named twice across the montage.
ks <- slices_spanning(ctx, overlay = "both", n = 8)

seen <- character()
lab_for <- function(k) {
  out <- list()
  for (nm in c("pos", "neg")) {
    L <- slice_region_labels(ctx, nm, k, n = 2, min_sep_mm = 22, min_local = 12,
                             exclude = seen,
                             avoid = if (length(out)) rbindlist(out) else NULL)
    if (nrow(L)) { seen <<- c(seen, L$lab); out[[nm]] <- L[, .(x, y, z, lab)] }
  }
  if (length(out)) rbindlist(out) else data.table(x = numeric(), y = numeric(),
                                                  z = numeric(), lab = character())
}
labs <- lapply(ks, lab_for)

mk_ax <- function(i) {
  d <- slice_dt(ctx, "axial", ks[i], paint = PAINT)
  L <- copy(labs[[i]])
  if (nrow(L)) L <- cbind(L, uv_of(ctx, d, "axial", L$x, L$y, L$z))
  brain_panel(d, labels = if (nrow(L)) L else NULL, lr = TRUE,
              title = z_label(ctx$i2z(ks[i])), base = 9)
}
per_row <- ceiling(length(ks) / 2)
rows <- split(seq_along(ks), ceiling(seq_along(ks) / per_row))
brains <- plot_grid(plotlist = lapply(rows, \(r) montage_row(lapply(r, mk_ax))),
                    ncol = 1)

bars <- plot_grid(NULL,
  cbar_panel(lp, ramp_pos, "t   Suicide > Neutral"), NULL,
  cbar_panel(ln, ramp_neg, "t   Neutral > Suicide"), NULL,
  nrow = 1, rel_widths = c(1.2, 1, 0.15, 1, 1.2))

ttl <- ggdraw() + draw_label(
  sprintf("H1   Imagery reactivity, axial series (%s)", MLAB),
  fontface = "bold", size = 12, x = 0, hjust = 0, colour = INK)
NOTE_TXT <- sprintf(paste0(
  "Whole-brain TFCE, permutation FWE p_corr < .05 (5000 permutations), N = 55. ",
  "Hot = Suicide > Neutral (%d voxels);\ncool = Neutral > Suicide (%d). Both ",
  "directions appear in every panel. Slices span the effect evenly, so labels name ",
  "the\nREGIONS VISIBLE on each panel, not separate corrected clusters — several ",
  "panels show one cluster's\nextension. Each region is named once. The cluster ",
  "table (group/clustertables_%s.txt) is the authority on cluster count.%s"),
  npos, nneg, TAG, PIN_NOTE)
note <- ggdraw() + draw_label(NOTE_TXT, size = 7.5, x = 0, hjust = 0, colour = MUTED,
  lineheight = 1.2)

# No embedded title or note (journal rule, as for the main figures): the supplement's
# figure legend carries the explanation, so numbers live in one place.
ggsave(OUT_AX,
  plot_grid(brains, bars, ncol = 1, rel_heights = c(1, 0.10)) +
    theme(plot.background = element_rect(fill = SURF, colour = NA)),
  width = 8.6, height = 5.0, dpi = 400, bg = SURF)

## ---- figure 2: triplanar at the dominant loci -------------------------------
loci <- rbindlist(list(
  cn[which.max(k)][, .(k, t, x, y, z, dir = "neg",
                       why = "largest cluster in H1 (and its highest t)")],
  cp[which.max(k)][, .(k, t, x, y, z, dir = "pos",
                       why = "largest Suicide > Neutral cluster")],
  cp[which.max(t)][, .(k, t, x, y, z, dir = "pos",
                       why = "highest t, Suicide > Neutral")]))
loci <- unique(loci, by = c("x", "y", "z"))
loci[, lab := mapply(atlas_label, x, y, z)]
loci[, lab := ifelse(grepl("REVIEW", lab), "white matter (no cortical label)",
                     sub("^(\\d+%\\s*)", "", sub(",\\s*\\d+%.*$", "", trimws(lab))))]
# ", anterior division" and friends are more precision than a row caption can carry.
loci[, lab := sub(",\\s*\\w+\\s+division$", "", lab)]
loci[, lab := sub("Precuneous", "Precuneus", lab)]   # match Figure 2's spelling
loci[, lab := sub("\\s+(Cortex|Gyrus)$", "", lab)]   # as short_label() does
# atlas_label() searches up to 8 mm for a cortical label when the peak itself has none, so a
# deep white-matter peak would otherwise be captioned with the nearest cortex alone.
in_wm <- function(x, y, z) {
  q <- \(a) paste(suppressWarnings(system2("atlasquery", c("-a", shQuote(a), "-c",
         sprintf("%g,%g,%g", x, y, z)), stdout = TRUE, stderr = FALSE)), collapse = " ")
  grepl("No label found", q("Harvard-Oxford Cortical Structural Atlas")) &&
    grepl("^[^%]*%\\s*\\w+ Cerebral White Matter", sub(".*</b><br>", "",
          q("Harvard-Oxford Subcortical Structural Atlas")))
}
loci[, wm := mapply(in_wm, x, y, z)]
loci[wm == TRUE & !grepl("^white matter", lab), lab := sprintf("White matter, near %s", tolower(lab))]

# Panel widths must follow each plane's own aspect ratio. All three panels use
# coord_fixed, so if they are given equal widths the tallest-aspect plane (axial,
# which spans x by y) becomes height-limited and renders visibly smaller than the
# other two. Width proportional to width/height makes all three the same height.
bw  <- c(x = diff(ctx$box$x) + 1, y = diff(ctx$box$y) + 1, z = diff(ctx$box$z) + 1)
ASP <- c(sagittal = unname(bw["y"] / bw["z"]),
         coronal  = unname(bw["x"] / bw["z"]),
         axial    = unname(bw["x"] / bw["y"]))

CROSS <- INK2
mk_tp <- function(r, plane) {
  idx <- switch(plane, axial = ctx$z2k(loci$z[r]), coronal = ctx$y2j(loci$y[r]),
                sagittal = ctx$x2i(loci$x[r]))
  d  <- slice_dt(ctx, plane, idx, paint = PAINT)
  uv <- uv_of(ctx, d, plane, loci$x[r], loci$y[r], loci$z[r])
  ttl <- switch(plane,
    axial    = sprintf("z = %+d", round(loci$z[r])),
    coronal  = sprintf("y = %+d", round(loci$y[r])),
    sagittal = sprintf("x = %+d", round(loci$x[r])))
  brain_panel(d, lr = plane != "sagittal", title = ttl, base = 9) +
    annotate("segment", x = uv$u, xend = uv$u, y = min(d$v), yend = max(d$v),
             colour = CROSS, linewidth = .22, alpha = .75) +
    annotate("segment", x = min(d$u), xend = max(d$u), y = uv$v, yend = uv$v,
             colour = CROSS, linewidth = .22, alpha = .75)
}
row_tp <- function(r) {
  side <- ggdraw() + draw_label(sprintf(
    "%s\n%s\npeak t = %.2f\n%d, %d, %d",
    c(pos = "Suicide > Neutral", neg = "Neutral > Suicide")[loci$dir[r]],
    loci$lab[r], loci$t[r], round(loci$x[r]), round(loci$y[r]),
    round(loci$z[r])),
    size = 8, x = 0, hjust = 0, vjust = .5, colour = INK, lineheight = 1.35)
  planes <- c("sagittal", "coronal", "axial")
  p <- lapply(planes, \(pl) mk_tp(r, pl))
  gap <- 0.10 * mean(ASP)
  plot_grid(plotlist = list(side, p[[1]], NULL, p[[2]], NULL, p[[3]]), nrow = 1,
            rel_widths = c(1.15 * mean(ASP), ASP[planes[1]], gap,
                           ASP[planes[2]], gap, ASP[planes[3]]))
}

ttl2 <- ggdraw() + draw_label(
  sprintf("H1   Dominant loci in all three planes (%s)", MLAB),
  fontface = "bold", size = 12, x = 0, hjust = 0, colour = INK)
NOTE2_TXT <- paste0(
  "Crosshairs mark each cluster's peak voxel; rows are ordered largest first. ",
  "Coordinates are MNI152NLin2009cAsym\n(the analysis grid) and differ by a few mm ",
  "from group/clustertables_", TAG, ".txt, which resamples to MNI152 2mm before\n",
  "querying the atlas — quote the table, not this figure. Colour scales are shared ",
  "with the axial series.", PIN_NOTE)
note2 <- ggdraw() + draw_label(NOTE2_TXT,
  size = 7.5, x = 0, hjust = 0, colour = MUTED, lineheight = 1.2)

ggsave(OUT_TP,
  plot_grid(plot_grid(plotlist = lapply(seq_len(nrow(loci)), row_tp), ncol = 1),
            bars, ncol = 1, rel_heights = c(1, 0.10)) +
    theme(plot.background = element_rect(fill = SURF, colour = NA)),
  width = 8.6, height = 5.8, dpi = 400, bg = SURF)

## ---- report ------------------------------------------------------------------
cat(sprintf("SAVED %s\n  slices z = %s\n", OUT_AX,
            paste(vapply(ks, \(k) sprintf("%+d", round(ctx$i2z(k))), ""), collapse = ", ")))
for (i in seq_along(ks))
  cat(sprintf("  z=%+3d  %s\n", round(ctx$i2z(ks[i])),
              if (nrow(labs[[i]])) paste(labs[[i]]$lab, collapse = ", ") else "-"))
cat(sprintf("SAVED %s\n", OUT_TP))
for (r in seq_len(nrow(loci)))
  cat(sprintf("  %-18s %-34s k=%5d  t=%5.2f  (%d, %d, %d)  [%s]\n",
              loci$dir[r], loci$lab[r], loci$k[r], loci$t[r],
              round(loci$x[r]), round(loci$y[r]), round(loci$z[r]), loci$why[r]))
cat(sprintf("  scales: pos t %.2f-%.2f   neg t %.2f-%.2f\n", lp[1], lp[2], ln[1], ln[2]))
