#!/usr/bin/env Rscript
# =============================================================================
# make_fig_cells.R — the four conditions, each against the implicit baseline.
#
#   Rscript code/make_fig_cells.R [variant]        # default A
#
# One row per condition (analytic/decentered x neutral/suicidal), the same axial slices
# in every row so the rows can be compared directly. Each map is the one-sample test of
# that condition's cope against baseline (group/<V>/Cell_*; TFCE, both tails, threshold
# from code/config.sh), drawn signed: warm = activation (condition > baseline), cool =
# deactivation (condition < baseline). One colour scale for all four rows.
#
# No embedded title or note; the legend carries the explanation (journal rule, as for
# the other figures).
#
# Reads : figures/figdata/<V>/{std_brain,Cell_<mode>_<content>_t}.nii.gz (prep_figdata.sh)
# Writes: figures/Figure_cells_vs_baseline.png
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(cowplot) })
ROOT <- Sys.getenv("MINDLOCK_ROOT", unset = "/media/normega/BigStore/Mindlock")
source(file.path(ROOT, "code", "fig_brain.R"))
V   <- (\(a) if (length(a)) a[1] else "A")(commandArgs(trailingOnly = TRUE))
FD  <- file.path(ROOT, "figures", "figdata", V)
OUT <- file.path(ROOT, "figures", "Figure_cells_vs_baseline.png")

CELLS <- c(Anal_Neutral = "Analytic\nneutral",  Anal_Suicide = "Analytic\nsuicidal",
           Dec_Neutral  = "Decentered\nneutral", Dec_Suicide = "Decentered\nsuicidal")
paths <- setNames(file.path(FD, sprintf("Cell_%s_t.nii.gz", names(CELLS))), names(CELLS))
miss  <- paths[!file.exists(paths)]
if (length(miss)) stop("missing — run code/prep_figdata.sh ", V, ":\n", paste(miss, collapse = "\n"))

ctx <- brain_ctx(file.path(FD, "std_brain.nii.gz"), overlays = as.list(paths))
# Split each signed map into a positive and a negative layer, so each tail gets its own
# ramp, and build the union used to choose slices.
any <- ctx$ov[[1]] * 0
for (nm in names(CELLS)) {
  a <- ctx$ov[[nm]]
  ctx$ov[[paste0(nm, "_pos")]] <- ifelse(a > 0, a, 0)
  ctx$ov[[paste0(nm, "_neg")]] <- ifelse(a < 0, -a, 0)
  any[a != 0] <- 1
}
ctx$ov$any <- any

# Common limits across all four conditions: from the smallest surviving |t| to the largest.
vals <- unlist(lapply(names(CELLS), \(nm) abs(ctx$ov[[nm]][ctx$ov[[nm]] != 0])))
lim  <- range(vals[is.finite(vals)])
ks   <- slices_spanning(ctx, overlay = "any", n = 6, qlim = c(.08, .95))

mk <- function(nm, k, first) {
  paint <- list()
  paint[[paste0(nm, "_neg")]] <- list(lims = lim, ramp = ramp_neg)
  paint[[paste0(nm, "_pos")]] <- list(lims = lim, ramp = ramp_pos)
  d <- slice_dt(ctx, "axial", k, paint = paint)
  brain_panel(d, lr = first && k == ks[1], title = if (first) z_label(ctx$i2z(k)) else NULL,
              base = 9) +
    coord_fixed(xlim = c(1, diff(ctx$box$x) + 1), ylim = c(1, diff(ctx$box$y) + 1),
                expand = FALSE)
}
rows <- lapply(seq_along(CELLS), function(r) {
  nm <- names(CELLS)[r]
  plot_grid(
    ggdraw() + draw_label(CELLS[[nm]], fontface = "bold", size = 8.5, colour = INK,
                          x = 0.92, hjust = 1, lineheight = 1),
    montage_row(lapply(ks, \(k) mk(nm, k, first = r == 1))),
    nrow = 1, rel_widths = c(0.13, 1))
})
inset <- function(p, w = 2.6) plot_grid(NULL, p, NULL, nrow = 1, rel_widths = c(1, w, 1))
bars <- plot_grid(
  inset(cbar_panel(lim, ramp_neg, "t   deactivation (condition < baseline)", base = 8)),
  inset(cbar_panel(lim, ramp_pos, "t   activation (condition > baseline)",   base = 8)),
  nrow = 1)
final <- plot_grid(plotlist = c(rows, list(bars)), ncol = 1,
                   rel_heights = c(1.12, 1, 1, 1, 0.32)) +
  theme(plot.background = element_rect(fill = SURF, colour = NA))
ggsave(OUT, final, width = 7.4, height = 6.4, dpi = 400, bg = SURF)

cat(sprintf("SAVED %s\n  slices z = %s\n  |t| range %.2f to %.2f\n", OUT,
            paste(vapply(ks, \(k) sprintf("%+d", round(ctx$i2z(k))), ""), collapse = ", "),
            lim[1], lim[2]))
for (nm in names(CELLS)) {
  a <- ctx$ov[[nm]]
  cat(sprintf("  %-22s display-grid voxels: activation %d, deactivation %d\n",
              sub("\n", " ", CELLS[[nm]]), sum(a > 0), sum(a < 0)))
}
