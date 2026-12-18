#!/usr/bin/env Rscript
# =============================================================================
# fig_brain.R — shared slice-rendering helpers for the MindLock brain figures.
#
#   source(file.path(Sys.getenv("MINDLOCK_ROOT"), "code", "fig_brain.R"))
#   # (sources palette.R itself; do not source both)
#
# Replaces the per-figure copies of this logic that make_fig2.py, make_fig3.py and
# make_fig4.py each carried separately (crop-to-bbox, z2k, greyscale windowing).
#
# THREE CONSISTENCY RULES, enforced here so no figure can break them
#
#   1. GLOBAL GREYSCALE WINDOW. The template is windowed once, on the 2nd/98th
#      percentile of in-brain voxels across the whole volume — never per slice.
#      Per-slice windowing makes the same tissue a different grey in each panel.
#   2. GLOBAL OVERLAY SCALE. Overlay colour limits are computed once across every
#      slice a figure will show, and the same limits are handed to every panel and
#      to the colourbar. Per-panel rescaling makes one colour mean two t values.
#   3. DERIVED ANNOTATION. Slice positions and region labels come from the cluster
#      table (code/cluster_tables.sh), not from typed-in coordinates, so a figure
#      regenerates correctly when the underlying maps change. Wording can be
#      overridden by name; positions cannot.
#
# ORIENTATION. Panels render NEUROLOGICAL (left hemisphere on the left, anterior
# up). Arrays are reoriented to RAS on load, so this holds regardless of how a
# given input NIfTI was stored. brain_panel(lr = TRUE) draws the L/R markers.
#
# COLOUR. Statistical overlays use the MAP_* ramp from palette.R — the documented
# exception to the hue rule (sign of effect, not condition). Everything else in a
# figure must obey palette.R.
# =============================================================================
suppressPackageStartupMessages({
  library(RNifti); library(ggplot2); library(data.table)
})

source(file.path(Sys.getenv("MINDLOCK_ROOT", unset = "/media/normega/BigStore/Mindlock"),
                 "code", "palette.R"))

## ---- ramps ------------------------------------------------------------------
# Two-stop light->saturated, per palette.R's MAP_* exception. If a map ever needs
# more dynamic range than this gives, add a third stop here — never in a figure
# script, or the figures drift apart again.
ramp_pos  <- colorRampPalette(c(MAP_POS_LO, MAP_POS))(101)
ramp_neg  <- colorRampPalette(c(MAP_NEG_LO, MAP_NEG))(101)
ramp_grey <- colorRampPalette(c("#3A3936", BRAIN))(101)

#' Map values to a ramp's hex codes, clamping outside `lims`.
ramp_hex <- function(v, lims, ramp) {
  f <- (v - lims[1]) / (lims[2] - lims[1])
  ramp[1 + round(100 * pmin(pmax(f, 0), 1))]
}

#' Composite `fg` over `bg` at opacity `alpha`, returning opaque hex.
#'
#' The panels paint one flattened hex per voxel via scale_fill_identity(), so a
#' semi-transparent layer has to be blended here rather than left to the renderer's
#' alpha. Used for context masks that must not hide the anatomy under them.
blend_hex <- function(fg, bg, alpha) {
  f <- grDevices::col2rgb(fg); b <- grDevices::col2rgb(bg)
  m <- round(f * alpha + b * (1 - alpha))
  grDevices::rgb(m[1, ], m[2, ], m[3, ], maxColorValue = 255)
}

## ---- context ----------------------------------------------------------------
#' Load a background template plus any number of overlays into one context.
#'
#' @param bg_path  display template, already on the stats grid (prep_figdata.sh).
#' @param overlays named list of paths. Zero/NA voxels are treated as absent.
#' @param pad      voxels of margin left around the brain bounding box.
#' @return a list carrying the arrays, the voxel<->mm maps, the crop box and the
#'         global greyscale window. Overlay limits are set later by ov_limits(),
#'         once the caller knows which slices the figure will actually show.
brain_ctx <- function(bg_path, overlays = list(), pad = 2) {
  ras <- function(p) { im <- readNifti(p); orientation(im) <- "RAS"; im }
  bg  <- ras(bg_path)
  ov  <- lapply(overlays, ras)

  for (nm in names(ov))
    if (!identical(dim(ov[[nm]]), dim(bg)))
      stop("overlay '", nm, "' is ", paste(dim(ov[[nm]]), collapse = "x"),
           " but the background is ", paste(dim(bg), collapse = "x"),
           " — resample it onto the stats grid in prep_figdata.sh")

  h <- niftiHeader(bg)
  # The display grid is diagonal (see fslhd: sto_xyz has no off-diagonal terms),
  # so voxel<->mm is one multiply per axis. A rotated grid would need the full
  # affine and these closures would be wrong — check before reusing elsewhere.
  off <- c(h$srow_x[4], h$srow_y[4], h$srow_z[4])
  scl <- c(h$srow_x[1], h$srow_y[2], h$srow_z[3])
  if (any(abs(c(h$srow_x[2:3], h$srow_y[c(1, 3)], h$srow_z[1:2])) > 1e-6))
    stop("display grid is not diagonal; brain_ctx() assumes it is")

  inb <- bg > 0
  wh  <- function(ax) range(which(apply(inb, ax, any)))
  bx  <- wh(1); by <- wh(2); bz <- wh(3)
  d   <- dim(bg)
  clamp <- function(r, n) c(max(1L, r[1] - pad), min(n, r[2] + pad))

  structure(list(
    bg = bg, ov = ov, hdr = h, dim = d,
    i2x = function(i) scl[1] * (i - 1) + off[1],
    i2y = function(j) scl[2] * (j - 1) + off[2],
    i2z = function(k) scl[3] * (k - 1) + off[3],
    x2i = function(x) as.integer(round((x - off[1]) / scl[1])) + 1L,
    y2j = function(y) as.integer(round((y - off[2]) / scl[2])) + 1L,
    z2k = function(z) as.integer(round((z - off[3]) / scl[3])) + 1L,
    box = list(x = clamp(bx, d[1]), y = clamp(by, d[2]), z = clamp(bz, d[3])),
    grey = unname(quantile(bg[inb], c(.02, .98), na.rm = TRUE))
  ), class = "brain_ctx")
}

#' Global colour limits for one overlay, over the slices a figure will show.
#'
#' @param ks axial slice indices the figure uses; NULL = whole volume.
#' @param lo floor of the scale. Defaults to the smallest present value, but pass
#'           the map's statistical threshold (e.g. 2.3) to make the light end of
#'           the ramp mean "just significant" rather than "smallest in this crop".
ov_limits <- function(ctx, name, ks = NULL, lo = NULL) {
  a <- ctx$ov[[name]]
  if (is.null(a)) stop("no overlay named '", name, "'")
  v <- if (is.null(ks)) a[] else a[, , ks]
  v <- v[is.finite(v) & v != 0]
  if (!length(v)) stop("overlay '", name, "' has no non-zero voxels in these slices")
  c(if (is.null(lo)) min(v) else lo, max(v))
}

## ---- slices -----------------------------------------------------------------
#' One slice as a long table of u/v display coordinates plus painted hex.
#'
#' Out-of-brain voxels are dropped rather than painted, so they take the panel
#' fill (white) — the "no black background" requirement.
#'
#' @param plane "axial" | "coronal" | "sagittal"
#' @param idx   voxel index along the slicing axis
#' @param paint named list, overlay name -> spec. Drawn in the order given, so
#'              later overlays sit on top of earlier ones. A spec is either
#'              list(lims=, ramp=) for a continuous map, or list(flat=<hex>) for a
#'              binary mask; either may add alpha= to blend with what is under it.
slice_dt <- function(ctx, plane = "axial", idx, paint = list()) {
  cut2 <- function(a) switch(plane,
    axial    = a[ctx$box$x[1]:ctx$box$x[2], ctx$box$y[1]:ctx$box$y[2], idx],
    coronal  = a[ctx$box$x[1]:ctx$box$x[2], idx, ctx$box$z[1]:ctx$box$z[2]],
    sagittal = a[idx, ctx$box$y[1]:ctx$box$y[2], ctx$box$z[1]:ctx$box$z[2]],
    stop("unknown plane '", plane, "'"))

  b  <- cut2(ctx$bg)
  d  <- data.table(u = rep(seq_len(nrow(b)), ncol(b)),
                   v = rep(seq_len(ncol(b)), each = nrow(b)),
                   bg = as.vector(b))
  # offsets so u/v can be turned back into voxel indices for label placement
  o  <- switch(plane,
    axial    = c(ctx$box$x[1], ctx$box$y[1]),
    coronal  = c(ctx$box$x[1], ctx$box$z[1]),
    sagittal = c(ctx$box$y[1], ctx$box$z[1]))
  setattr(d, "uv_offset", o - 1L)

  d[, fill := NA_character_]
  d[bg > 0, fill := ramp_hex(bg, ctx$grey, ramp_grey)]
  for (nm in names(paint)) {
    p <- paint[[nm]]
    d[, .val := as.vector(cut2(ctx$ov[[nm]]))]
    hit <- which(is.finite(d$.val) & d$.val != 0 & !is.na(d$fill))
    if (length(hit)) {
      new <- if (!is.null(p$flat)) rep(p$flat, length(hit))
             else ramp_hex(d$.val[hit], p$lims, p$ramp)
      if (!is.null(p$alpha)) new <- blend_hex(new, d$fill[hit], p$alpha)
      d[hit, fill := new]
    }
    d[, .val := NULL]
  }
  d[!is.na(fill)]
}

#' Turn MNI mm into the u/v of a slice table produced by slice_dt().
uv_of <- function(ctx, d, plane, x, y, z) {
  o <- attr(d, "uv_offset")
  ij <- switch(plane,
    axial    = cbind(ctx$x2i(x), ctx$y2j(y)),
    coronal  = cbind(ctx$x2i(x), ctx$z2k(z)),
    sagittal = cbind(ctx$y2j(y), ctx$z2k(z)))
  data.table(u = ij[, 1] - o[1], v = ij[, 2] - o[2])
}

## ---- panels -----------------------------------------------------------------
#' One brain panel.
#'
#' @param labels data.table with u, v, lab — region annotations, repelled. Optional
#'               nx / ny columns nudge a label's text (panel units) off its marker,
#'               for labels that would otherwise be repelled onto tissue.
#' @param lr     draw the L/R hemisphere markers (axial/coronal only).
#' @param title  slice caption, e.g. "z = +6".
#' @param halo   outline label text in the page colour (legible on tissue).
brain_panel <- function(d, labels = NULL, lr = FALSE, title = NULL, base = 11,
                        halo = FALSE) {
  g <- ggplot() +
    geom_raster(data = d, aes(u, v, fill = fill)) +
    scale_fill_identity(guide = "none") +
    coord_fixed(expand = FALSE) +
    theme_brain(base) +
    labs(subtitle = title)

  if (lr) {
    # TOP corners. Not mid-height, where the brain is widest and a marker would
    # sit on cortex; and not the bottom corners either — occipital clusters are
    # labelled down there, and ggrepel cannot see annotate() marks to avoid them.
    # Anterior is up, so the frontal pole leaves both top corners clear.
    ru <- range(d$u); rv <- range(d$v)
    pad <- 0.03 * diff(ru)
    g <- g + annotate("text", x = ru[1] + pad, y = rv[2] - pad, label = "L",
                      hjust = 0, vjust = 1, size = base / 3.6, colour = INK2) +
             annotate("text", x = ru[2] - pad, y = rv[2] - pad, label = "R",
                      hjust = 1, vjust = 1, size = base / 3.6, colour = INK2)
  }
  if (!is.null(labels) && nrow(labels)) {
    g <- g +
      geom_point(data = labels, aes(u, v), shape = 21, size = 2.2, stroke = .7,
                 colour = INK, fill = NA) +
      ggrepel::geom_text_repel(
        data = labels, aes(u, v, label = lab), size = base / 3.7, colour = INK,
        nudge_x = if (is.null(labels$nx)) 0 else labels$nx,
        nudge_y = if (is.null(labels$ny)) 0 else labels$ny,
        # halo: a thin page-coloured outline so text stays legible over tissue.
        bg.color = if (halo) SURF else NA, bg.r = if (halo) .12 else 0,
        fontface = "bold", lineheight = .95, box.padding = .55,
        min.segment.length = 0, segment.colour = INK, segment.size = .3,
        max.overlaps = Inf, seed = 1)
  }
  g
}

#' A standalone colourbar panel.
#'
#' scale_fill_identity() gives no legend, which is the price of painting the brain
#' and its overlay from one fill scale. So the bar is its own small plot with a
#' real axis — which is also how Figures 2 and 4 want it (horizontal, underneath).
cbar_panel <- function(lims, ramp, label, horizontal = TRUE, base = 11,
                       breaks = waiver()) {
  v <- seq(lims[1], lims[2], length.out = 256)
  d <- data.table(v = v, fill = ramp_hex(v, lims, ramp))
  thin <- theme_void(base_size = base) +
    theme(plot.background  = element_rect(fill = SURF, colour = NA),
          panel.background = element_rect(fill = SURF, colour = NA),
          legend.position  = "none")

  if (horizontal) {
    ggplot(d, aes(v, 1, fill = fill)) + geom_raster() +
      scale_fill_identity() +
      scale_x_continuous(label, breaks = breaks, expand = c(0, 0),
                         position = "bottom") +
      thin +
      theme(axis.text.x  = element_text(colour = INK2, size = base - 3.5,
                                        margin = margin(t = 1)),
            axis.title.x = element_text(colour = INK2, size = base - 3,
                                        margin = margin(t = 1.5)),
            axis.ticks.x = element_line(colour = AXIS, linewidth = .25),
            axis.ticks.length.x = unit(1.4, "pt"))
  } else {
    ggplot(d, aes(1, v, fill = fill)) + geom_raster() +
      scale_fill_identity() +
      scale_y_continuous(label, breaks = breaks, expand = c(0, 0),
                         position = "right") +
      thin +
      theme(axis.text.y  = element_text(colour = INK2, size = base - 3.5,
                                        margin = margin(l = 1)),
            axis.title.y = element_text(colour = INK2, size = base - 3, angle = -90,
                                        margin = margin(l = 1.5)),
            axis.ticks.y = element_line(colour = AXIS, linewidth = .25),
            axis.ticks.length.y = unit(1.4, "pt"))
  }
}

## ---- cluster tables ---------------------------------------------------------
#' Read one section of group/clustertables_<V>.txt.
#'
#' Sections are matched on a substring of the "### ..." heading, e.g. "H2".
#' Columns: k, t, x, y, z, ho (the raw Harvard-Oxford string).
#'
#' NOTE ON SPACE. cluster_tables.sh resamples to FSL's MNI152 2mm before querying
#' the atlas, so these peaks are MNI152NLin6 coordinates while the display grid is
#' 2009c. The two differ by a few mm. That is fine for anchoring a leader line —
#' it is not good enough to quote as a peak coordinate, so don't reuse these for
#' the manuscript table; take those from the text file itself.
#' @param lmax also return the "lmax" rows — local maxima inside the cluster listed
#'             above them, which cluster_tables.sh emits at a fixed minimum
#'             separation. They have no extent of their own, so each INHERITS its
#'             parent cluster's k: a maximum inside a 26 519-voxel cluster should
#'             outrank a 40-voxel cluster wherever k is used to prioritise or filter.
#'             The returned `is_lmax` column keeps the two kinds distinguishable.
read_cluster_table <- function(path, section, lmax = FALSE) {
  ln <- readLines(path, warn = FALSE)
  hd <- grep("^###", ln)
  hit <- hd[grepl(section, ln[hd], fixed = TRUE)]
  if (!length(hit)) stop("no cluster-table section matching '", section, "' in ", path)
  if (length(hit) > 1)
    stop("'", section, "' matches ", length(hit), " sections: ",
         paste(sQuote(trimws(sub("^###\\s*", "", ln[hit]))), collapse = ", "))
  nxt <- hd[hd > hit]
  body <- ln[(hit + 1):(if (length(nxt)) nxt[1] - 1 else length(ln))]

  rx  <- "^\\s*(\\d+)\\s+([-0-9.]+)\\s+(-?\\d+)\\s+(-?\\d+)\\s+(-?\\d+)\\s+(.*?)\\s*$"
  rxl <- "^\\s*lmax\\s+([-0-9.]+)\\s+(-?\\d+)\\s+(-?\\d+)\\s+(-?\\d+)\\s+(.*?)\\s*$"
  # Walked in order, not vectorised, because an lmax row's k comes from the most
  # recent cluster row above it.
  rows <- list(); kcur <- NA_integer_
  for (s in body) {
    m <- regmatches(s, regexec(rx, s))[[1]]
    if (length(m) == 7) {
      kcur <- as.integer(m[2])
      rows[[length(rows) + 1]] <- list(k = kcur, t = as.numeric(m[3]),
        x = as.integer(m[4]), y = as.integer(m[5]), z = as.integer(m[6]),
        ho = m[7], is_lmax = FALSE)
      next
    }
    if (!lmax) next
    ml <- regmatches(s, regexec(rxl, s))[[1]]
    if (length(ml) == 6 && !is.na(kcur))
      rows[[length(rows) + 1]] <- list(k = kcur, t = as.numeric(ml[2]),
        x = as.integer(ml[3]), y = as.integer(ml[4]), z = as.integer(ml[5]),
        ho = ml[6], is_lmax = TRUE)
  }
  if (!length(rows)) stop("section '", section, "' has no parsable cluster rows")
  rbindlist(rows)
}

#' Shorten a Harvard-Oxford string to something printable on a brain panel.
#'
#' Keeps the highest-probability structure only, drops the probability and the
#' "<x> division" qualifier, and prefixes the hemisphere from the peak's x sign
#' (unless the atlas name already says Left/Right, as the subcortical one does).
short_label <- function(ho, x) {
  s <- trimws(ho)
  s <- sub("^near\\s+", "", s)
  s <- sub("\\s*\\((?:4|8)mm\\)$", "", s, perl = TRUE)
  # HO carries its own rename history in the name itself, e.g. "Juxtapositional
  # Lobule Cortex (formerly Supplementary Motor Cortex)". Nothing a figure label
  # can use — drop the parenthetical before the length-reducing rules below.
  s <- sub("\\s*\\(formerly[^)]*\\)", "", s, perl = TRUE)
  wm <- grepl("REVIEW", s) | grepl("Cerebral White Matter", s)

  s <- sub("^\\d+%\\s*", "", s)              # leading probability
  s <- sub(",\\s*\\d+%.*$", "", s)           # drop all but the first structure
  # Sub-part qualifiers: "..., posterior division", "..., pars triangularis". Both
  # are more precision than a figure label can carry, and "Inferior Frontal Gyrus,
  # pars triangularis" is far too long to sit on a slice.
  s <- sub(",\\s*(\\w+\\s+division|pars\\s+\\w+).*$", "", s)
  s <- sub("\\s+(Cortex|Gyrus)$", "", s)

  # Hemisphere comes from the peak's x sign, except where the atlas name already
  # carries it (the subcortical atlas says "Left Thalamus"); then take it from the
  # name and strip it, so "Left Thalamus" and a left-sided cortical hit both come
  # out in the same "L <region>" form.
  side <- ifelse(x < -4, "L ", ifelse(x > 4, "R ", ""))
  own  <- grepl("^(Left|Right)\\b", s)
  side[own] <- paste0(substr(s[own], 1, 1), " ")
  s[own]    <- sub("^(Left|Right)\\s+", "", s[own])

  # Lower case the region: HO names are common anatomical nouns, and Title Case
  # next to the hand-written overrides ("L insula / operculum") looked like two
  # different conventions in one panel.
  s <- tolower(s)
  s <- sub("^insular$", "insula", s)
  # Harvard-Oxford misspells it ("Precuneous Cortex"); print the anatomical name.
  s <- sub("precuneous", "precuneus", s, fixed = TRUE)
  # Even shorn of its parenthetical, "juxtapositional lobule" is both too long for
  # a slice and not what anyone reading the figure calls it. The atlas states the
  # equivalence itself, so use the conventional name.
  s <- sub("^juxtapositional lobule$", "SMA", s)
  s[wm] <- "white matter"
  paste0(side, s)
}

#' Move a label anchor onto the nearest suprathreshold voxel in the slice shown.
#'
#' A cluster's peak rarely sits exactly on a displayed slice, so its (x, y) can
#' land on background. The anchor is nudged to the nearest surviving voxel in that
#' slice — the leader line then points at the blob the label names. If nothing
#' suprathreshold is within `max_mm`, the anchor is left where it was.
snap_to_sig <- function(ctx, name, k, x, y, max_mm = 14) {
  a  <- ctx$ov[[name]][, , k]
  ij <- which(is.finite(a) & a != 0, arr.ind = TRUE)
  if (!nrow(ij)) return(data.table(x = x, y = y))
  sx <- ctx$hdr$srow_x[1]; sy <- ctx$hdr$srow_y[2]
  out <- data.table(x = x, y = y)
  for (r in seq_along(x)) {
    dx <- (ij[, 1] - ctx$x2i(x[r])) * sx
    dy <- (ij[, 2] - ctx$y2j(y[r])) * sy
    d  <- sqrt(dx^2 + dy^2)
    w  <- which.min(d)
    if (d[w] <= max_mm) out[r, `:=`(x = ctx$i2x(ij[w, 1]), y = ctx$i2y(ij[w, 2]))]
  }
  out
}

#' Cluster table -> the printable label set, filtered and reworded.
#'
#' @param kmin    ignore clusters smaller than this (2 mm voxels).
#' @param drop_wm drop clusters whose peak is in white matter. They belong in the
#'                cluster table for completeness but are not nameable regions, and
#'                "L white matter" on a figure tells the reader nothing.
#' @param drop_weak drop clusters whose atlas label came from cluster_tables.sh's
#'                outward search — the "near <x>% <region> (4mm)" rows. Those mean
#'                the peak itself has NO cortical label and a name was borrowed from
#'                up to 8 mm away, sometimes at a few percent probability. Left in,
#'                they read exactly like a confident label. The H1 Suicide > Neutral
#'                peak is the cautionary case: "near 3% Central Opercular Cortex
#'                (4mm)" over a peak that is 100% right cerebral white matter, in a
#'                cluster that is 65% white matter and 5% ventricle overall.
#' @param rename  wording overrides keyed by the derived label, e.g.
#'                c("L insula" = "L insula /\noperculum"). Positions stay derived,
#'                so an override can change what a cluster is called but never
#'                where it is; an unmatched key degrades to the atlas wording.
cluster_labels <- function(clus, kmin = 40, drop_wm = TRUE, drop_weak = TRUE,
                           rename = character()) {
  cl <- copy(clus)[k >= kmin]
  if (!nrow(cl)) stop("no clusters at or above kmin = ", kmin)
  cl[, weak := grepl("^\\s*near\\b", ho)]
  cl[, lab := short_label(ho, x)]
  if (drop_weak && any(cl$weak))
    message("cluster_labels(): dropping ", sum(cl$weak),
            " cluster(s) whose label came from an outward atlas search: ",
            paste(sprintf("%s (k=%d, %s)", cl[weak == TRUE, lab], cl[weak == TRUE, k],
                          trimws(cl[weak == TRUE, ho])), collapse = "; "))
  if (drop_weak) cl <- cl[weak == FALSE]
  # grepl, not ==: short_label() has already prefixed a hemisphere, so a
  # white-matter peak reads "L white matter" rather than "white matter".
  if (drop_wm) cl <- cl[!grepl("white matter", lab, fixed = TRUE)]
  if (!nrow(cl)) stop("no cluster at or above kmin = ", kmin,
                      " has a label the peak itself supports")
  if (length(rename)) {
    i <- match(cl$lab, names(rename))
    cl[!is.na(i), lab := unname(rename[i[!is.na(i)]])]
  }
  cl[, `:=`(x = as.numeric(x), y = as.numeric(y))]   # snapped anchors are sub-voxel
  cl[]
}

#' Axial slices that carry any of an overlay, inferior to superior.
sig_slices <- function(ctx, overlay = "t") {
  a <- ctx$ov[[overlay]]
  k <- ctx$box$z[1]:ctx$box$z[2]
  k <- k[vapply(k, function(kk) any(is.finite(a[, , kk]) & a[, , kk] != 0), TRUE)]
  if (!length(k)) stop("overlay '", overlay, "' has no suprathreshold voxels")
  k
}

#' n slices evenly spanning the extent of an overlay.
#'
#' USE THIS FOR AN EXTENSIVE MAP. H2 is 13366 voxels spread from z = -17 to +41
#' with no dominant slice (the densest carries 875 voxels, the tenth-densest 596),
#' so two slices chosen by cluster coverage would misrepresent it as focal. A
#' montage that spans the effect and names each cluster once keeps the extent
#' information while still sparing the reader from decoding coordinates.
#'
#' @param qlim quantiles of the suprathreshold z distribution to span. Trimming
#'             the tails stops a handful of stray voxels from stretching the
#'             montage over slices that show almost nothing.
slices_spanning <- function(ctx, overlay = "t", n = 6, qlim = c(.02, .98)) {
  a  <- ctx$ov[[overlay]]
  ks <- sig_slices(ctx, overlay)
  w  <- vapply(ks, function(kk) sum(is.finite(a[, , kk]) & a[, , kk] != 0), 0L)
  zs <- rep(vapply(ks, ctx$i2z, 0), w)                  # one entry per voxel
  lim <- unname(quantile(zs, qlim))
  want <- seq(lim[1], lim[2], length.out = n)
  k <- unique(vapply(want, function(z) ks[which.min(abs(vapply(ks, ctx$i2z, 0) - z))], 0L))
  sort(k)
}

#' Few slices chosen to name as many clusters as possible (sparse maps).
#'
#' Greedy set cover, not a per-slice ranking. Ranking slices independently by the
#' cluster volume peaking on them fails when the two largest clusters peak one
#' slice apart: the separation rule discards the second, and the figure spends a
#' panel on whatever peaks elsewhere. Scoring each slice by the volume it can show
#' and has not already had claimed makes successive slices add regions instead.
slices_covering <- function(ctx, cl, overlay = "t", n = 2, sep = 3, ztol = 8) {
  cand <- sig_slices(ctx, overlay)
  cl   <- copy(cl)[, id := .I]
  # z_mm resolved before the data.table call: cl has a column k (cluster size),
  # which would shadow a slice index of the same name inside j.
  showable <- lapply(vapply(cand, ctx$i2z, 0),
                     function(z_mm) cl[abs(z - z_mm) <= ztol, id])
  zc   <- vapply(cand, ctx$i2z, 0)
  keep <- integer(); claimed <- integer()
  repeat {
    if (length(keep) >= n) break
    gain <- cost <- numeric(length(cand))
    for (i in seq_along(cand)) {
      new <- setdiff(showable[[i]], claimed)
      if ((length(keep) && min(abs(keep - cand[i])) < sep) || !length(new)) {
        gain[i] <- -1; cost[i] <- Inf; next
      }
      s <- cl[id %in% new]
      gain[i] <- sum(s$k)
      # Tiebreak: adjacent slices routinely claim the same clusters, so prefer the
      # one sitting closest to the peaks it claims, weighted by cluster size.
      # Without this the first tied slice wins arbitrarily, and a cluster whose
      # peak is at the edge of ztol can then fail attach_labels()' tighter max_dz
      # and be dropped from a figure it belongs in.
      cost[i] <- sum(s$k * abs(zc[i] - s$z)) / sum(s$k)
    }
    if (all(gain <= 0)) break
    i <- order(-gain, cost)[1]
    keep <- c(keep, cand[i]); claimed <- c(claimed, setdiff(showable[[i]], claimed))
  }
  sort(keep)
}

#' Assign each cluster to exactly one displayed slice and anchor it there.
#'
#' Each label appears once, so a montage names its regions without repeating them.
#'
#' `max_dz` IS DELIBERATELY TIGHT, and must stay that way. Letting labels migrate
#' further to spread them across panels was tried and abandoned: eligibility can
#' only be tested by asking whether some suprathreshold voxel sits near the peak's
#' in-plane position, and that cannot tell one cluster's voxels from another's. On
#' the H2 map it put "L supramarginal" (peak z = +30) on the z = +14 panel, 5 mm
#' from a voxel belonging to the insula cluster 16 mm below its own peak. Doing
#' that soundly needs per-cluster masks — a cluster-index image from FSL `cluster`,
#' carried alongside the thresholded map — which the pipeline does not yet produce.
#' Until it does, a label stays within `max_dz` of its own peak, where the nearest
#' suprathreshold voxel is overwhelmingly likely to be its own.
#'
#' Choose slices that sit ON cluster peaks (slices_covering) rather than spanning
#' the map, and this constraint costs nothing: every label lands at dz ~ 0.
#'
#' @param max_dz  furthest a label may sit from its peak, in mm.
#' @param snap_mm in-plane radius searched for a suprathreshold voxel to anchor to.
#' @param max_per soft cap on labels per panel; exceeded only if nothing else is
#'                eligible.
#' @return labels (one data.table per slice, with the mm offset actually used),
#'         and `dropped` — clusters no displayed slice could honestly carry.
attach_labels <- function(ctx, cl, ks, overlay = "t", max_dz = 8,
                          snap_mm = 10, max_per = 2) {
  zk <- vapply(ks, ctx$i2z, 0)

  # eligibility + the anchor each (cluster, slice) pair would use
  anchor <- vector("list", nrow(cl))
  for (r in seq_len(nrow(cl))) {
    e <- lapply(seq_along(ks), function(i) {
      if (abs(zk[i] - cl$z[r]) > max_dz) return(NULL)
      s <- snap_to_sig(ctx, overlay, ks[i], cl$x[r], cl$y[r], max_mm = snap_mm)
      moved <- s$x != cl$x[r] | s$y != cl$y[r]
      inplane <- sqrt((s$x - cl$x[r])^2 + (s$y - cl$y[r])^2)
      # snap_to_sig() returns the input unchanged when nothing is in range; an
      # unmoved anchor is only valid if the peak's own voxel is suprathreshold.
      a <- ctx$ov[[overlay]][ctx$x2i(cl$x[r]), ctx$y2j(cl$y[r]), ks[i]]
      if (!moved && !(is.finite(a) && a != 0)) return(NULL)
      list(slice = i, x = s$x, y = s$y, cost = abs(zk[i] - cl$z[r]) + inplane)
    })
    anchor[[r]] <- Filter(Negate(is.null), e)
  }

  load <- integer(length(ks))
  put  <- rep(NA_integer_, nrow(cl))
  ax   <- ay <- rep(NA_real_, nrow(cl))
  for (r in order(-cl$k)) {                       # largest cluster picks first
    e <- anchor[[r]]
    if (!length(e)) next
    sc <- vapply(e, function(z) z$cost, 0)
    ld <- load[vapply(e, function(z) z$slice, 0L)]
    pick <- e[[order(pmin(ld, max_per), sc)[1]]]   # least crowded, then nearest
    put[r] <- pick$slice; ax[r] <- pick$x; ay[r] <- pick$y
    load[pick$slice] <- load[pick$slice] + 1L
  }

  cl <- copy(cl)[, `:=`(.slice = put, .ax = ax, .ay = ay)]
  labels <- lapply(seq_along(ks), function(i)
    cl[!is.na(.slice) & .slice == i,
       .(x = .ax, y = .ay, z, lab, k, t, dz = zk[i] - z)])
  list(labels = labels, dropped = cl[is.na(.slice), .(lab, k, z)])
}

#' Convenience: label set + slices + assignment in one call.
#'
#' @param layout "span" for an extensive map (montage across its extent),
#'               "cover" for a sparse one (fewest slices naming most clusters).
pick_slices <- function(ctx, clus, overlay = "t", layout = c("span", "cover"),
                        n = 6, kmin = 40, sep = 3, ztol = 8, drop_wm = TRUE,
                        rename = character(), qlim = c(.02, .98),
                        max_dz = 8, snap_mm = 10, max_per = 2) {
  layout <- match.arg(layout)
  cl <- cluster_labels(clus, kmin = kmin, drop_wm = drop_wm, rename = rename)
  ks <- if (layout == "span") slices_spanning(ctx, overlay, n = n, qlim = qlim)
        else                  slices_covering(ctx, cl, overlay, n = n, sep = sep, ztol = ztol)
  at <- attach_labels(ctx, cl, ks, overlay = overlay, max_dz = max_dz,
                      snap_mm = snap_mm, max_per = max_per)
  list(k = ks, z = vapply(ks, ctx$i2z, 0),
       labels = at$labels, dropped = at$dropped, clusters = cl)
}

#' Slice caption. sprintf("%+d", 0) gives "+0", which looks like a typo.
z_label <- function(z) { r <- round(z); if (r == 0) "z = 0" else sprintf("z = %+d", r) }

#' A row of brain panels with a gap between them.
#'
#' plot_grid() butts panels together, which puts one slice's "R" marker directly
#' beside the next slice's "L" — a montage then reads as "... R L ... R L ...". The
#' gap is cosmetic but the ambiguity it removes is not.
montage_row <- function(panels, gap = 0.05) {
  if (length(panels) < 2) return(cowplot::plot_grid(plotlist = panels, nrow = 1))
  inter <- rep(list(NULL), length(panels) - 1)
  cells <- c(rbind(panels[-length(panels)], inter), panels[length(panels)])
  w     <- c(rbind(rep(1, length(panels) - 1), rep(gap, length(panels) - 1)), 1)
  cowplot::plot_grid(plotlist = cells, nrow = 1, rel_widths = w)
}

## ---- labelling what a slice actually shows -----------------------------------
#' Harvard-Oxford label at one MNI coordinate.
#'
#' Same fallback ladder as cluster_tables.sh's holabel(): cortical atlas, then the
#' subcortical atlas for the structures it covers well, then a short outward search
#' for nearby grey matter, then give up and call it white matter. Keeping the two
#' in step matters — the figure and the manuscript table should not disagree about
#' what a region is called.
atlas_label <- function(x, y, z) {
  q <- function(atlas, x, y, z) {
    out <- suppressWarnings(system2("atlasquery",
      c("-a", shQuote(atlas), "-c", sprintf("%g,%g,%g", x, y, z)),
      stdout = TRUE, stderr = FALSE))
    out <- sub(".*</b><br>", "", paste(out, collapse = " "))
    if (grepl("No label found", out) || !nzchar(trimws(out))) "" else trimws(out)
  }
  ctx_ <- q("Harvard-Oxford Cortical Structural Atlas", x, y, z)
  if (nzchar(ctx_)) return(ctx_)
  sub_ <- q("Harvard-Oxford Subcortical Structural Atlas", x, y, z)
  if (grepl("Thalamus|Putamen|Pallidum|Caudate|Hippocampus|Amygdala|Accumbens|Brain-Stem",
            sub_)) return(sub_)
  for (d in c(4, 8))
    for (o in list(c(d,0,0), c(-d,0,0), c(0,d,0), c(0,-d,0), c(0,0,d), c(0,0,-d))) {
      nc <- q("Harvard-Oxford Cortical Structural Atlas", x + o[1], y + o[2], z + o[3])
      if (nzchar(nc)) return(nc)
    }
  "*** REVIEW: predominantly white matter ***"
}

#' Name the regions visible on one slice, from that slice's own local maxima.
#'
#' USE THIS WHEN THE QUESTION IS "what are the blobs on this panel". Cluster-peak
#' labelling (cluster_labels + attach_labels) answers a different question — where
#' the whole-brain clusters are — and on an extensive map it leaves later slices
#' bare, because their blobs are the superior extensions of clusters already named
#' on an earlier panel. H2 is exactly that case: at z = +31 every visible blob
#' belongs to the insula/operculum or occipital cluster peaking near z = +4.
#'
#' Labels here therefore name REGIONS SHOWN, not independent findings, and a figure
#' using them should say so — otherwise a reader counts four labels and infers four
#' corrected clusters. The cluster table remains the authority for that.
#'
#' @param n          maximum labels for this slice.
#' @param min_sep_mm minimum in-plane separation between labelled maxima.
#' @param min_local  suprathreshold voxels required within `radius_mm` of a
#'                   maximum, so specks and single-voxel fringes are not named.
#' @param exclude    labels to drop (e.g. ones already used on another panel).
#' @param avoid      data.table of x/y mm already labelled on this panel, so a
#'                   topped-up label is not placed on top of a cluster label.
slice_region_labels <- function(ctx, overlay = "t", k, n = 4, min_sep_mm = 22,
                                min_local = 12, radius_mm = 8,
                                exclude = character(), avoid = NULL) {
  a  <- ctx$ov[[overlay]][, , k]
  ij <- which(is.finite(a) & a != 0, arr.ind = TRUE)
  if (!nrow(ij)) return(data.table(x = numeric(), y = numeric(), z = numeric(),
                                   lab = character(), t = numeric()))
  sx <- ctx$hdr$srow_x[1]; sy <- ctx$hdr$srow_y[2]
  tv <- a[ij]
  ord <- order(-tv)

  sel <- integer()
  for (r in ord) {
    if (length(sel) >= n) break
    xr <- ctx$i2x(ij[r, 1]); yr <- ctx$i2y(ij[r, 2])
    d <- sqrt(((ij[, 1] - ij[r, 1]) * sx)^2 + ((ij[, 2] - ij[r, 2]) * sy)^2)
    if (sum(d <= radius_mm) < min_local) next
    if (length(sel)) {
      ds <- sqrt(((ij[sel, 1] - ij[r, 1]) * sx)^2 + ((ij[sel, 2] - ij[r, 2]) * sy)^2)
      if (min(ds) < min_sep_mm) next
    }
    if (!is.null(avoid) && nrow(avoid) &&
        min(sqrt((avoid$x - xr)^2 + (avoid$y - yr)^2)) < min_sep_mm) next
    sel <- c(sel, r)
  }
  if (!length(sel)) return(data.table(x = numeric(), y = numeric(), z = numeric(),
                                      lab = character(), t = numeric()))

  out <- data.table(x = ctx$i2x(ij[sel, 1]), y = ctx$i2y(ij[sel, 2]),
                    z = ctx$i2z(k), t = tv[sel])
  out[, lab := short_label(mapply(atlas_label, x, y, z), x)]
  out <- out[!grepl("white matter", lab, fixed = TRUE) & !(lab %in% exclude)]
  unique(out, by = "lab")[order(-t)]
}
