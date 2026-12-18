#!/usr/bin/env Rscript
# =============================================================================
# make_fig4.R — Figure 4 (exploratory): rumination -> greater analytic reactivity.
#
#   Rscript code/make_fig4.R [variant]        # default A (the primary)
#
#   Left  montage: rumination slope (hot) inside the independent analytic-reactivity
#         territory (blue), with a horizontal colourbar underneath.
#   Right scatter: per-subject rumination vs analytic reactivity in the 6 mm
#         L-insula sphere at the H2 native peak (MNI -35, 10, 7).
#
# Replaces make_fig4.py. Changes beyond the language port:
#
#   1. THE BLUE LAYER IS MODE_BLUE, and that is not an arbitrary choice — the mask
#      IS the Analytic condition's reactivity territory, so palette.R's rule (hue
#      encodes cognitive mode) applies to it directly rather than as an exception.
#      The hot layer is a signed statistical effect and so uses MAP_POS. Two
#      different semantics in one panel, each correctly assigned.
#   2. Regions in the montage are named, from the slice's own local maxima. The
#      rumination map is uncorrected p < .01 and has no cluster table, so there are
#      no corrected peaks to label — these name what is visible, nothing more.
#   3. The scatter's fit and CI band come from geom_smooth(method = "lm") instead of
#      a hand-rolled polyfit plus residual-SE band.
#
# THE BOOTSTRAP CI WILL NOT MATCH THE PYTHON. make_fig4.py drew 10000 resamples from
# numpy's default_rng(20260725); R cannot reproduce that stream, so the interval
# shifts in the second decimal. This is safe to accept only because the rot_z
# confound re-run changes every number in this figure anyway — do not quote the old
# interval alongside a map rebuilt from the new first level.
#
# Inputs from prep_figdata.sh; not regenerated here.
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(cowplot) })

ROOT <- Sys.getenv("MINDLOCK_ROOT", unset = "/media/normega/BigStore/Mindlock")
source(file.path(ROOT, "code", "fig_brain.R"))

V    <- (\(a) if (length(a)) a[1] else "A")(commandArgs(trailingOnly = TRUE))
FD   <- file.path(ROOT, "figures", "figdata", V)
ROI  <- file.path(FD, "roi")
CSV  <- file.path(ROOT, "repo", "Data", "scalesWithComposite.csv")
OUT  <- file.path(ROOT, "figures", sprintf("Figure4_rumination_%s.png", V))

need <- c(file.path(FD, c("std_brain.nii.gz", "react_mask_Anal.nii.gz", "rum_t.nii.gz")),
          file.path(ROI, c("subjects.txt", "sph1_c4.txt")), CSV)
for (p in need)
  if (!file.exists(p)) stop("missing input: ", p, "\n  run: bash code/prep_figdata.sh ", V)

## ---- left: montage ----------------------------------------------------------
ctx <- brain_ctx(file.path(FD, "std_brain.nii.gz"), overlays = list(
  react = file.path(FD, "react_mask_Anal.nii.gz"),
  rum   = file.path(FD, "rum_t.nii.gz")))

lims <- ov_limits(ctx, "rum")
ks   <- slices_spanning(ctx, "rum", n = 4, qlim = c(.05, .95))

RENAME <- c(
  "L intracalcarine"    = "L intra-\ncalcarine",
  "R intracalcarine"    = "R intra-\ncalcarine",
  "L lateral occipital" = "L lateral\noccipital",
  "R lateral occipital" = "R lateral\noccipital",
  "L occipital fusiform" = "L occipital\nfusiform",
  "R occipital fusiform" = "R occipital\nfusiform",
  "L parahippocampal"   = "L para-\nhippocampal",
  "L temporal occipital fusiform" = "L temporo-\noccipital",
  "L inferior temporal" = "L inferior\ntemporal")

# One label per region across the whole montage: a region named on an earlier slice
# is excluded from later ones, so the panels add information instead of repeating.
used <- character()
labs <- vector("list", length(ks))
for (i in seq_along(ks)) {
  L <- slice_region_labels(ctx, "rum", ks[i], n = 2, min_sep_mm = 24,
                           min_local = 8, exclude = used)
  j <- match(L$lab, names(RENAME))
  raw <- L$lab
  L[!is.na(j), lab := unname(RENAME[j[!is.na(j)]])]
  used <- c(used, raw)
  labs[[i]] <- L
}

mkbrain <- function(i) {
  d <- slice_dt(ctx, "axial", ks[i], paint = list(
    react = list(flat = MODE_BLUE, alpha = 0.40),
    rum   = list(lims = lims, ramp = ramp_pos)))
  L <- labs[[i]]
  if (nrow(L)) L <- cbind(L, uv_of(ctx, d, "axial", L$x, L$y, L$z))
  brain_panel(d, labels = if (nrow(L)) L else NULL, lr = TRUE,
              title = z_label(ctx$i2z(ks[i])), base = 9)
}
# Leading spacer keeps the montage clear of the "A" panel label, which otherwise
# lands on the first slice's z caption.
montage <- plot_grid(NULL, montage_row(lapply(seq_along(ks), mkbrain)),
                     nrow = 1, rel_widths = c(0.04, 1))
bar     <- cbar_panel(lims, ramp_pos, "Rumination slope (t)", horizontal = TRUE, base = 9)
panelA  <- plot_grid(montage,
                     plot_grid(NULL, bar, NULL, nrow = 1, rel_widths = c(1, 1.5, 1)),
                     ncol = 1, rel_heights = c(1, 0.16))

## ---- right: scatter ---------------------------------------------------------
subs <- readLines(file.path(ROI, "subjects.txt"))
subs <- subs[nzchar(trimws(subs))]
y    <- scan(file.path(ROI, "sph1_c4.txt"), quiet = TRUE)
if (length(subs) != length(y))
  stop("subjects.txt (", length(subs), ") and sph1_c4.txt (", length(y), ") disagree")

sc <- fread(CSV)
# RRS-10 TOTAL, brooding + reflection — the pre-registration asks for the total, not
# brooding alone. Same definition as the H3 covariate in group_analysis.sh.
sc[, rrs := RRS_brooding + RRS_reflection]
d  <- data.table(subid = as.integer(sub("^sub-0*", "", subs)), react = y)
d  <- merge(d, sc[, .(subid = as.integer(subid), rrs)], by = "subid", all.x = TRUE)
d  <- d[is.finite(rrs) & is.finite(react)]
n  <- nrow(d)

r  <- cor(d$rrs, d$react)
set.seed(20260725)
bs <- replicate(10000, { i <- sample.int(n, n, replace = TRUE)
                         suppressWarnings(cor(d$rrs[i], d$react[i])) })
ci <- quantile(bs[is.finite(bs)], c(.025, .975))

panelB <- ggplot(d, aes(rrs, react)) +
  geom_hline(yintercept = 0, colour = AXIS, linewidth = .4, linetype = "dotted") +
  geom_smooth(method = "lm", formula = y ~ x, colour = MAP_POS,
              fill = MAP_POS_LO, linewidth = 1.0, alpha = .45, se = TRUE) +
  geom_point(size = 1.9, colour = MAP_POS, fill = SURF, shape = 21, stroke = .7) +
  labs(x = "Rumination (RRS-10 total)",
       y = "L-insula analytic reactivity\n(Suicide − Neutral, a.u.)",
       subtitle = sprintf("r = %+.2f   95%% CI [%.2f, %.2f]", r, ci[1], ci[2])) +
  theme_ml(9) + theme(plot.subtitle = element_text(colour = INK, size = 9))

## ---- compose ----------------------------------------------------------------
body <- plot_grid(panelA, panelB, nrow = 1, rel_widths = c(2.3, 1),
                  labels = c("A", "B"), label_fontface = "bold", label_size = 12,
                  hjust = 0)

title <- ggdraw() + draw_label(
  "Rumination and analytic-mode reactivity (exploratory, null)",
  fontface = "bold", size = 12, x = 0, hjust = 0, colour = INK)
# The p_corr here was hardcoded at .037 from the pre-confound-fix small-volume run. On the
# corrected confounds that test does NOT survive (p_corr = .065, 0 voxels; group/svc_matrix_A.txt),
# and no cell of the 12-test specificity matrix does. The figure shows an uncorrected slope map
# inside an independently defined territory, so the caption has to say the correction failed —
# otherwise the panel reads as a positive result it no longer is.
note <- ggdraw() + draw_label(sprintf(paste0(
  "A: blue = analytic-reactivity territory (independent, TFCE p_corr < .05); hot = rumination slope,",
  " uncorrected p < .01.\nLabels name regions shown, not corrected clusters. The rumination effect",
  " does NOT survive small-volume correction within the blue\nterritory (p_corr = .065, 0 voxels);",
  " no cell of the 12-test specificity matrix survives.  n = %d."), n),
  size = 7.5, x = 0, hjust = 0, colour = MUTED, lineheight = 1.2)

# No embedded title or note (journal rule, as for the main figures): the supplement's
# figure legend carries the explanation, so numbers live in one place.
final <- plot_grid(body, ncol = 1) +
  theme(plot.background = element_rect(fill = SURF, colour = NA))

ggsave(OUT, final, width = 9.0, height = 3.3, dpi = 400, bg = SURF)

cat(sprintf("SAVED %s\n  slices z = %s  |  rum t %.2f-%.2f  |  r = %+.3f  CI [%.2f, %.2f]  n = %d\n",
            OUT, paste(vapply(ks, function(k) sprintf("%+d", round(ctx$i2z(k))), ""),
                       collapse = ", "), lims[1], lims[2], r, ci[1], ci[2], n))
for (i in seq_along(ks))
  cat(sprintf("  z=%+3d  %s\n", round(ctx$i2z(ks[i])),
              if (nrow(labs[[i]])) paste(gsub("\n", "", labs[[i]]$lab), collapse = ", ") else "-"))
