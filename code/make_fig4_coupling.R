#!/usr/bin/env Rscript
# =============================================================================
# make_fig4_coupling.R — main-text Figure 4: prefrontal coupling under decentering
#
# Combines panels drawn by two other scripts, so the data and styling stay in one place:
#   A, B  from make_H4_figure.R   (per-participant coupling; within-participant change)
#   C     drawn here from group/connectivity/full_matrix_mode_effect.txt (all network pairs)
#   D     from make_fig_network.R (the data-driven component as a chord diagram)
# The full versions of both figures (twelve-specification curve, 90-region matrix,
# threshold curve) are supplementary figures.
#
# Only titles are restated here, in plain language for a clinical readership.
#
# Reads : figures/figdata/fig4_panels_H4.rds, figures/figdata/fig4_panel_network.rds,
#         group/connectivity/full_matrix_mode_effect.txt (PARSED, never typed in)
# Writes: figures/Figure4_coupling.{png,pdf}
#
# Usage:  Rscript code/make_H4_figure.R && Rscript code/make_fig_network.R &&
#         Rscript code/make_fig4_coupling.R
# =============================================================================
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(cowplot)
})
ROOT <- Sys.getenv("MINDLOCK_ROOT", unset = "/media/normega/BigStore/Mindlock")
FD   <- file.path(ROOT, "figures", "figdata")
source(file.path(ROOT, "code", "palette.R"))

for (f in c("fig4_panels_H4.rds", "fig4_panel_network.rds"))
  if (!file.exists(file.path(FD, f)))
    stop("missing ", f, ": run make_H4_figure.R and make_fig_network.R first")
h4  <- readRDS(file.path(FD, "fig4_panels_H4.rds"))
net <- readRDS(file.path(FD, "fig4_panel_network.rds"))

PLAIN <- c("ECN/FPN" = "Executive control", "DMN" = "Default mode", "SMN" = "Somatomotor",
           "SAL" = "Salience", "VIS" = "Visual", "other" = "Other")

pA <- h4$A + labs(title = "A   Each participant, in each mode",
                  subtitle = "Coupling between prefrontal default-mode and executive regions")
pB <- h4$B + labs(title = "B   Change under decentering",
                  subtitle = "One dot per participant; the shaded side is the predicted direction")
# Only the systems present in the component get a legend key.
keep <- intersect(names(PLAIN), net$present)
pD_chord <- suppressMessages(
  net$B + scale_fill_manual(values = net$SYSPAL, breaks = keep, labels = PLAIN[keep],
                            name = NULL) +
    labs(title = "D   Whole-brain check: regions whose coupling increased together"))

## ---- C: change in coupling for every network pair --------------------------------
# One cell per pair of the seven networks: the five CAREN networks plus the prefrontal
# subdivisions of DMN and ECN. Fill = Decentered - Analytic (Fisher z); outlined = FDR < .05
# over the 19 independent pairs; grey = nested pairs (a network with its own subdivision),
# which are excluded from correction. The registered H4 pair is marked.
ff <- readLines(file.path(ROOT, "group", "connectivity", "full_matrix_mode_effect.txt"))
rows <- grep("^[A-Za-z_]+:[A-Za-z_]+ +[-+]", ff, value = TRUE)
if (length(rows) != 21) stop("expected 21 network pairs, parsed ", length(rows))
fm <- rbindlist(lapply(strsplit(trimws(rows), " +"), function(x) data.table(
  pair = x[1], b = as.numeric(x[2]), pfdr = suppressWarnings(as.numeric(x[5])),
  nested = any(x == "[nested]"))))
fm[, c("n1", "n2") := tstrsplit(pair, ":", fixed = TRUE)]
NETS <- c(ECN_pfc = "Executive,\nprefrontal", ECN = "Executive", DMN_pfc = "Default mode,\nprefrontal",
          DMN = "Default mode", SMN = "Somatomotor", SAL = "Salience", VIS = "Visual")
fm[, `:=`(i = pmax(match(n1, names(NETS)), match(n2, names(NETS))),   # row: later network
          j = pmin(match(n1, names(NETS)), match(n2, names(NETS))))]  # column: earlier
fm[, sig := !nested & !is.na(pfdr) & pfdr < .05]
fm[, reg := pair %in% c("DMN_pfc:ECN_pfc", "ECN_pfc:DMN_pfc")]
lim <- ceiling(max(abs(fm$b)) * 100) / 100
pC <- ggplot(fm, aes(j, i)) +
  # width/height set explicitly: on a subset, geom_tile infers them from that subset's own
  # spacing, which drew the two nested cells as oversized blocks
  geom_tile(data = fm[nested == FALSE], aes(fill = b), colour = SURF, linewidth = .8,
            width = 1, height = 1) +
  geom_tile(data = fm[nested == TRUE], fill = GRID, colour = SURF, linewidth = .8,
            width = 1, height = 1) +
  geom_tile(data = fm[sig == TRUE], fill = NA, colour = INK, linewidth = .7,
            width = .9, height = .9) +
  geom_text(data = fm[nested == FALSE], aes(label = ifelse(abs(b) < .005, "0.00", sprintf("%+.2f", b))),
            size = 2.7, colour = INK) +
  geom_text(data = fm[reg == TRUE], label = "H4", size = 2.4, fontface = "bold",
            colour = INK, nudge_y = .3) +
  scale_fill_gradient2(low = MAP_NEG, mid = "#FFFFFF", high = MAP_POS, midpoint = 0,
                       limits = c(-lim, lim), breaks = c(-0.1, 0, 0.1),
                       name = "Change in coupling\n(decentered - analytic)") +
  scale_x_continuous(breaks = 1:6, labels = NETS[1:6], expand = c(0, 0)) +
  scale_y_reverse(breaks = 2:7, labels = NETS[2:7], expand = c(0, 0)) +
  coord_fixed() +
  labs(title = "C   Every pair of networks",
       subtitle = "Outlined: significant after correction; grey: a network with its own subdivision",
       x = NULL, y = NULL) +
  theme_ml(10) +
  theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 40, hjust = 1),
        legend.position = "right", legend.title = element_text(size = 8),
        legend.text = element_text(size = 7))

# A B on top; C (network level) then D (region level) below, so scale runs pair -> networks
# -> whole brain.
fig <- plot_grid(plot_grid(pA, pB, nrow = 1, rel_widths = c(1, 1.15)),
                 plot_grid(pC, pD_chord, nrow = 1, rel_widths = c(1.1, 1)),
                 ncol = 1, rel_heights = c(1, 1.1)) +
  theme(plot.background = element_rect(fill = SURF, colour = NA))
ggsave(file.path(ROOT, "figures", "Figure4_coupling.png"), fig,
       width = 12.5, height = 11.5, dpi = 300, bg = SURF)
ggsave(file.path(ROOT, "figures", "Figure4_coupling.pdf"), fig,
       width = 12.5, height = 11.5, bg = SURF)
cat("wrote figures/Figure4_coupling.{png,pdf}\n")
