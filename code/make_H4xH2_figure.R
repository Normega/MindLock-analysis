#!/usr/bin/env Rscript
# =============================================================================
# SUPERSEDED, 2026-09-04. figures/H4xH2.png is written by
# code/H4xH2_coupling_differentiation.R (its last line), not by this script. This one
# still expects columns `x_c3`/`x_c4` in group/H4xH2_subject_level.csv, which that script
# stopped writing when it was rewritten; running it now fails in cor.test with an
# unhelpful message. Kept for its panel-A brain-slice code, which nothing else has.
#
# Do not "fix" it by pointing it at whatever columns happen to exist — that would give two
# scripts writing one figure from different ROIs, which is how the AAL-90 figure came to be
# drawn from N = 55 data under an N = 56 timestamp.
# =============================================================================
stop("superseded — figures/H4xH2.png is produced by code/H4xH2_coupling_differentiation.R")

# =============================================================================
# make_H4xH2_figure.R — figure for the exploratory coupling x differentiation result
#
#  A  where the effect is: the TFCE-corrected covariate cluster on the template
#  B  the decomposition: coupling vs Analytic reactivity (the larger component)
#  C  the decomposition: coupling vs Decentered reactivity (opposite sign)
#
# B and C together are the point: high-coupling participants converge on the
# middle from BOTH ends, which is why the difference score correlates so strongly
# while neither condition alone shows "global blunting".
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(RNifti); library(ggplot2) })
ROOT <- Sys.getenv("MINDLOCK_ROOT", unset = "/media/normega/BigStore/Mindlock")

BLUE <- "#2a78d6"; ORNG <- "#eb6834"; SURF <- "#fcfcfb"
INK <- "#0b0b0b"; INK2 <- "#52514e"; MUTED <- "#898781"; GRID <- "#e1e0d9"; AXIS <- "#c3c2b7"
th <- theme_minimal(base_size = 11, base_family = "sans") +
  theme(plot.background = element_rect(fill = SURF, colour = NA),
        panel.background = element_rect(fill = SURF, colour = NA),
        panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = GRID, linewidth = .3),
        axis.line = element_line(colour = AXIS, linewidth = .3),
        axis.text = element_text(colour = INK2), axis.title = element_text(colour = INK2),
        plot.title = element_text(colour = INK, face = "bold", size = 12),
        plot.subtitle = element_text(colour = INK2, size = 9, lineheight = 1.15),
        plot.caption = element_text(colour = MUTED, size = 8, hjust = 0),
        strip.text = element_text(colour = INK, face = "bold", size = 9))

## ---- A: cluster on the template ---------------------------------------------
bg  <- readNifti(file.path(ROOT, "figures", "figdata", "A", "std_brain.nii.gz"))
sig <- readNifti(file.path(ROOT, "group", "roi_h4h2", "XCLUST.nii.gz")) > 0.5
hdr <- niftiHeader(readNifti(file.path(ROOT, "group", "roi_h4h2", "XCLUST.nii.gz")))
# voxel k -> MNI z via the sform (diagonal on this grid)
zmm <- function(k) round(hdr$srow_z[3] * (k - 1) + hdr$srow_z[4])
per <- apply(sig, 3, sum)
ks  <- sort(order(per, decreasing = TRUE)[1:5])          # 5 slices with most signal

mk <- rbindlist(lapply(ks, function(k) {
  b <- bg[, , k]; s <- sig[, , k]
  data.table(x = rep(seq_len(nrow(b)), ncol(b)), y = rep(seq_len(ncol(b)), each = nrow(b)),
             bg = as.vector(b), sig = as.vector(s),
             slice = factor(sprintf("z = %+d", zmm(k)), levels = sprintf("z = %+d", sapply(ks, zmm))))
}))
mk[, bgn := pmin(bg / quantile(bg[bg > 0], .99), 1)]
pA <- ggplot(mk, aes(x, y)) +
  geom_raster(aes(fill = bgn), show.legend = FALSE) +
  scale_fill_gradient(low = "#000000", high = "#d8d8d4") +
  geom_raster(data = mk[sig == TRUE], fill = ORNG, alpha = .95) +
  facet_wrap(~slice, nrow = 1) + coord_fixed() +
  labs(title = "A   Where coupling predicts reduced differentiation",
       subtitle = "TFCE-corrected covariate cluster (p_corr < .05, peak p = .006), 666 voxels, left postcentral / superior parietal.\nNeurological convention; template = MNI152NLin2009cAsym on the analysis grid.") +
  theme_void(base_family = "sans") +
  theme(plot.background = element_rect(fill = SURF, colour = NA),
        strip.text = element_text(colour = INK2, size = 9),
        plot.title = element_text(colour = INK, face = "bold", size = 12),
        plot.subtitle = element_text(colour = INK2, size = 9, lineheight = 1.15))

## ---- B / C: the decomposition ------------------------------------------------
D <- fread(file.path(ROOT, "group", "H4xH2_subject_level.csv"))
mkpanel <- function(col, ttl, sub) {
  y <- D[[col]]; ct <- cor.test(D$conn_diff, y)
  ggplot(data.table(x = D$conn_diff, y = y), aes(x, y)) +
    geom_hline(yintercept = 0, colour = GRID, linewidth = .3) +
    geom_smooth(method = "lm", formula = y ~ x, colour = BLUE, fill = BLUE, alpha = .13, linewidth = .8) +
    geom_point(colour = ORNG, size = 2, alpha = .8) +
    geom_point(size = 2, shape = 21, fill = NA, colour = SURF, stroke = .5) +
    annotate("text", x = -Inf, y = Inf, hjust = -0.08, vjust = 1.6, size = 3.4,
             colour = INK, fontface = "bold",
             label = sprintf("r = %+.3f, p = %s", ct$estimate,
                             ifelse(ct$p.value < 1e-4, "<.0001", sprintf("%.4f", ct$p.value)))) +
    labs(title = ttl, subtitle = sub,
         x = "coupling difference  z(Decentered) - z(Analytic)",
         y = "reactivity in cluster  (Suicide - Neutral)") + th
}
pB <- mkpanel("x_c4", "B   Analytic reactivity  (the larger component)",
              "Higher coupling -> markedly LOWER reactivity when analytic.")
pC <- mkpanel("x_c3", "C   Decentered reactivity",
              "Higher coupling -> HIGHER reactivity when decentered. Opposite sign, so not global blunting.")

g <- gridExtra::arrangeGrob(
  pA, gridExtra::arrangeGrob(pB, pC, ncol = 2), nrow = 2, heights = c(1, 1.15))
g <- gridExtra::arrangeGrob(g, bottom = grid::textGrob(
  paste0("EXPLORATORY, unregistered. Panel A is a TFCE-corrected whole-brain covariate test and is not circular. ",
         "Panels B-C decompose WITHIN that cluster, so their magnitudes are\ninflated by selection — the informative part is the opposite SIGN of the two components, which is not fixed by the selection. ",
         "N = 55. Both components survive partialling mean framewise displacement."),
  gp = grid::gpar(fontsize = 8, col = MUTED, fontfamily = "sans"), hjust = 0, x = 0.01))
ggsave(file.path(ROOT, "figures", "H4xH2_cluster.png"), g, width = 12, height = 8.5, dpi = 200, bg = SURF)
cat("wrote figures/H4xH2_cluster.png\n")
