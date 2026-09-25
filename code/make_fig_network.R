#!/usr/bin/env Rscript
# make_fig_network.R — figure for the AAL-90 connectivity analysis.
#
#   Rscript code/make_fig_network.R
#
# THE PROBLEM WITH GRAPHING 90 NODES. A force-directed layout of 4,005 edges is a hairball
# that shows nothing, and plotting all edges on a brain is worse — anatomical position is not
# what the result is about. Two views carry the finding between them:
#
#   A  THE FULL MATRIX, rows and columns ordered by system. Nothing is thresholded, so the
#      reader sees the whole difference including how weak it is edge-by-edge. The ECN row and
#      column bands are visible as structure, not as a claim.
#   B  THE NBS COMPONENT AS A CHORD DIAGRAM. Only 38 edges survive at t > 3.5, which is few
#      enough to draw honestly. Nodes sit on a circle grouped by system, so which systems the
#      component links is readable at a glance — and the ABSENCE of visual cortex, which is
#      part of the finding, is visible as an empty sector.
#   C  THE THRESHOLD CURVE, because NBS is threshold-dependent and the result strengthening as
#      the threshold rises is itself evidence. Hiding that behind one chosen threshold would
#      overstate the result at t > 3.5 and understate the argument.
#
# Chords are drawn with ggforce::geom_bezier — control point at the circle centre — rather than
# by adding a dependency on circlize or igraph.
#
# Reads : group/connectivity/aal90_{mean_diff,tstat,nodes,nbs_edges}.csv
# Writes: figures/Figure6_network.png
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(cowplot); library(ggforce)
})
ROOT <- Sys.getenv("MINDLOCK_ROOT", unset = "/media/normega/BigStore/Mindlock")
source(file.path(ROOT, "code", "palette.R"))
G <- function(...) file.path(ROOT, "group", "connectivity", ...)

nodes <- fread(G("aal90_nodes.csv"))
M     <- as.matrix(fread(G("aal90_mean_diff.csv"), header = FALSE))
edges <- fread(G("aal90_nbs_edges.csv"))

SYS <- c("ECN/FPN", "DMN", "SMN", "SAL", "VIS", "other")
SYSPAL <- c("ECN/FPN" = MAP_POS, "DMN" = MODE_ORANGE, "SMN" = MODE_BLUE,
            "SAL" = "#8E6FB5", "VIS" = "#4CA97A", "other" = NEUTRAL_PT)
nodes[, system := factor(system, levels = SYS)]
setorder(nodes, system, name)
ord <- nodes$idx                                   # display order, grouped by system

## ---- A: full matrix, ordered by system --------------------------------------
Mo <- M[ord, ord]
dt <- as.data.table(expand.grid(r = seq_len(90), c = seq_len(90)))
dt[, v := as.vector(Mo)]
lim <- quantile(abs(dt$v), .98)                    # trim so a few extremes do not own the scale
bnd <- cumsum(nodes[, .N, by = system]$N)
lab <- nodes[, .(mid = mean(.I)), by = system]

pA <- ggplot(dt, aes(c, r, fill = pmin(pmax(v, -lim), lim))) +
  geom_raster() +
  scale_fill_gradient2(low = MAP_NEG, mid = "#FFFFFF", high = MAP_POS, midpoint = 0,
                       limits = c(-lim, lim), name = "Δ Fisher-z\n(Dec − Ana)",
                       breaks = c(-round(lim,2), 0, round(lim,2))) +
  geom_hline(yintercept = bnd[-length(bnd)] + .5, colour = INK2, linewidth = .3) +
  geom_vline(xintercept = bnd[-length(bnd)] + .5, colour = INK2, linewidth = .3) +
  scale_x_continuous(breaks = lab$mid, labels = lab$system, expand = c(0, 0)) +
  scale_y_reverse(breaks = lab$mid, labels = lab$system, expand = c(0, 0)) +
  coord_fixed() +
  labs(title = "A   All region pairs, ordered by system", x = NULL, y = NULL) +
  theme_ml(9) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
        axis.text.y = element_text(size = 7), panel.grid = element_blank(),
        legend.key.width = unit(7, "pt"), legend.key.height = unit(26, "pt"),
        legend.title = element_text(size = 7), legend.text = element_text(size = 6.5),
        plot.title = element_text(face = "bold", size = 10, colour = INK))

## ---- B: NBS component as a chord diagram ------------------------------------
inC <- sort(unique(c(edges$i, edges$j)))
nd  <- nodes[idx %in% inC]; setorder(nd, system, name)
nd[, ang := seq(pi/2, pi/2 - 2*pi, length.out = .N + 1)[seq_len(.N)]]
nd[, `:=`(x = cos(ang), y = sin(ang))]
pos <- setNames(seq_len(nrow(nd)), nd$idx)
e2 <- merge(merge(edges, nd[, .(i = idx, x1 = x, y1 = y)], by = "i"),
            nd[, .(j = idx, x2 = x, y2 = y)], by = "j")
e2[, eid := .I]
# bezier: start, control at centre (pulled toward it by chord length), end
bez <- rbindlist(lapply(seq_len(nrow(e2)), function(k) {
  r <- e2[k]; d <- sqrt((r$x1 - r$x2)^2 + (r$y1 - r$y2)^2)
  cx <- (r$x1 + r$x2) / 2 * (1 - 0.75 * d / 2); cy <- (r$y1 + r$y2) / 2 * (1 - 0.75 * d / 2)
  data.table(eid = r$eid, t = r$t,
             x = c(r$x1, cx, r$x2), y = c(r$y1, cy, r$y2))
}))
# AAL names are long; abbreviate so the ring labels do not clip or collide
abbr <- function(x) { x <- gsub("Frontal","F",x); x <- gsub("Parietal","Par",x)
  x <- gsub("Cingulum","Cing",x); x <- gsub("Supp_Motor_Area","SMA",x)
  x <- gsub("SupraMarginal","SupraMarg",x); x <- gsub("Postcentral","PostCG",x)
  x <- gsub("Precentral","PreCG",x); x <- gsub("Temporal","Temp",x)
  x <- gsub("_Medial","Med",x); x <- gsub("_"," ",x); x }
nd[, lab := abbr(name)]
pB <- ggplot() +
  geom_bezier(data = bez, aes(x, y, group = eid), colour = MAP_POS, linewidth = .5, alpha = .5) +
  geom_point(data = nd, aes(x, y, fill = system), shape = 21, size = 3, stroke = .4,
             colour = INK) +
  geom_text(data = nd, aes(x * 1.13, y * 1.13, label = lab,
                           angle = ifelse(x < 0, ang * 180/pi + 180, ang * 180/pi),
                           hjust = ifelse(x < 0, 1, 0)), size = 2.0, colour = INK) +
  scale_fill_manual(values = SYSPAL, name = NULL, drop = FALSE) +
  coord_fixed(xlim = c(-2.0, 2.0), ylim = c(-1.62, 1.62), clip = "off") +
  labs(title = "B   The surviving component") +
  theme_void(base_size = 9) +
  theme(plot.background = element_rect(fill = SURF, colour = NA),
        legend.position = "bottom", legend.text = element_text(size = 7),
        plot.title = element_text(face = "bold", size = 10, colour = INK, hjust = 0))

## ---- C: threshold curve ------------------------------------------------------
# PARSED from group/connectivity/aal90_nbs.txt, not typed. These four points were hardcoded
# until 2026-09-04, and went stale the moment the sample changed: the figure was still
# drawing the N = 55 curve after every other panel had been rebuilt at N = 56. The TFNBS
# annotation below is parsed for the same reason -- it used to assert that TFNBS returned
# "the same 38 edges", which stopped being true.
nbs_txt <- readLines(G("aal90_nbs.txt"))
# Only the table rows: "<thr> Dec>Ana <edges> <nodes> <p>". The prose lines further down the
# file also contain "Dec>Ana" and would parse to NA, silently dropping points from the curve.
cv_lines <- grep("^\\s*[0-9.]+\\s+Dec>Ana\\s+[0-9]+\\s+[0-9]+\\s+[0-9.]+\\s*$", nbs_txt, value = TRUE)
cv <- rbindlist(lapply(cv_lines, function(l) {
  f <- strsplit(trimws(l), "\\s+")[[1]]
  data.table(thr = as.numeric(f[1]), edges = as.integer(f[3]),
             nodes = as.integer(f[4]), p = as.numeric(f[5]))
}))
setorder(cv, thr)
stopifnot(nrow(cv) >= 3)
tf_txt <- readLines(G("aal90_tfnbs.txt"))
tf_n   <- as.integer(sub(".*=== Dec>Ana: (\\d+) of .*", "\\1",
                         grep("=== Dec>Ana:", tf_txt, value = TRUE)[1]))
tf_lab <- sprintf("TFNBS (no threshold chosen): %d edges survive FWE < .05", tf_n)
pC <- ggplot(cv, aes(thr, p)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = .05, ymax = Inf, fill = CONTEXT, alpha = .4) +
  geom_hline(yintercept = .05, colour = INK2, linetype = "22", linewidth = .4) +
  geom_line(colour = MAP_POS, linewidth = .8) +
  geom_point(colour = MAP_POS, size = 2.6) +
  geom_text(aes(label = paste0(edges, " edges")), nudge_y = 0.09, size = 2.4, colour = INK2) +
  annotate("text", x = 2.02, y = min(cv$p) * 1.3, hjust = 0, size = 2.5, colour = INK,
           label = tf_lab) +
  scale_y_log10("p (FWE)", breaks = c(.0005, .001, .01, .05, .1)) +
  scale_x_continuous("edge-forming threshold (t)", breaks = cv$thr) +
  expand_limits(y = c(min(cv$p) / 2.5, max(cv$p) * 3)) +
  labs(title = "C   Component size and significance across edge-forming thresholds") +
  theme_ml(9) + theme(plot.title = element_text(face = "bold", size = 10, colour = INK))

# NO EMBEDDED TITLE OR NOTE. Everything explanatory belongs in the manuscript's figure
# legend: journals typeset legends themselves, and text baked into the image cannot be
# edited, translated or made accessible. Only what the picture cannot carry otherwise --
# panel letters, axis labels, slice positions, colourbar scales -- is drawn here.
# Panel B is also reused in the main-text Figure 4 (code/make_fig4_coupling.R).
dir.create(file.path(ROOT, "figures", "figdata"), showWarnings = FALSE)
saveRDS(list(B = pB, SYSPAL = SYSPAL, present = as.character(unique(nd$system))),
        file.path(ROOT, "figures", "figdata", "fig4_panel_network.rds"))
final <- plot_grid(plot_grid(pA, pB, nrow = 1, rel_widths = c(1, 1.15)),
                   pC, ncol = 1, rel_heights = c(1, 0.42)) +
  theme(plot.background = element_rect(fill = SURF, colour = NA))
ggsave(file.path(ROOT, "figures", "Figure6_network.png"), final,
       width = 11.0, height = 7.6, dpi = 400, bg = SURF)
cat("SAVED figures/Figure6_network.png\n")
cat(sprintf("  component: %d edges, %d nodes; systems: %s\n", nrow(edges), nrow(nd),
            paste(nd[, .N, by = system][order(-N)][, paste0(system, " ", N)], collapse = ", ")))
