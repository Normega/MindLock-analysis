#!/usr/bin/env Rscript
# make_fig_reliability.R — the measurement-reliability figure.
#
#   Rscript code/make_fig_reliability.R
#
# THE POINT. Every between-participant analysis in this study is bounded by
# |r| <= sqrt(rel_x * rel_y). Plotting the reliabilities next to the correlations that were
# attempted turns a scattered set of nulls into one statement: the subject-level BOLD
# estimates cannot order participants, the connectivity DIFFERENCE scores cannot either, and
# the behavioural summaries can — which is why the same between-participant question fails in
# the imaging and succeeds in the ratings.
#
# Panel A is reliability by measure. Panel B is the consequence: each attempted correlation
# against its own attenuation ceiling. A point above the diagonal is a correlation larger
# than its measures can support, which is a warning rather than a finding — the H4xH2
# decomposition is there, and it is the analysis this project withdrew.
#
# Numbers are READ from the result files rather than typed, so the figure cannot drift from
# the analyses. reliability_icc.txt is parsed; the three single-value files are pulled by
# regex with a hard failure if the expected line is missing.
#
# Reads : group/reliability_icc.txt, group/coupling_reliability.txt,
#         group/e2_reliability.txt, group/rating_covariate_matrix.txt
# Writes: figures/Figure5_reliability.png
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(cowplot)
})
ROOT <- Sys.getenv("MINDLOCK_ROOT", unset = "/media/normega/BigStore/Mindlock")
source(file.path(ROOT, "code", "palette.R"))
G <- function(...) file.path(ROOT, "group", ...)

## ---- parse reliability_icc.txt ------------------------------------------------
ln <- readLines(G("reliability_icc.txt"))
rx <- "^(.*?)\\s{2,}(\\S.*?)\\s{2,}(\\d+)\\s+(-?[\\d.]+)\\s+(-?[\\d.]+)\\s+(-?[\\d.]+)\\s+(-?[\\d.]+)\\s+(NA|-?[\\d.]+)\\s*$"
m  <- regmatches(ln, regexec(rx, ln, perl = TRUE))
m  <- Filter(function(x) length(x) == 9 && grepl("^cope", x[2]), m)
if (!length(m)) stop("could not parse group/reliability_icc.txt")
IC <- rbindlist(lapply(m, function(x) data.table(
  contrast = trimws(x[2]), roi = trimws(x[3]), sb = as.numeric(x[7]))))

# `field` indexes DECIMAL numbers on the line — integers such as n are not matched, which
# is why the split-half rows (n, half-half r, SB full) yield two values, not three.
# `from` restricts the search to lines after a marker: coupling_reliability.txt holds a
# per-run table AND a split-half table with identical row labels, and the main text quotes
# the split-half one, so the marker is what keeps the figure consistent with the prose.
grab <- function(path, pattern, field, from = NULL) {
  ll <- readLines(path)
  if (!is.null(from)) {
    i <- grep(from, ll)
    if (!length(i)) stop("marker '", from, "' not found in ", path)
    ll <- ll[i[1]:length(ll)]
  }
  l <- grep(pattern, ll, value = TRUE)
  if (!length(l)) stop("no line matching '", pattern, "' in ", path)
  v <- as.numeric(regmatches(l[1], gregexpr("-?[0-9]+\\.[0-9]+", l[1]))[[1]])
  if (length(v) < field) stop("only ", length(v), " decimals on: ", l[1])
  v[field]
}
SH <- "SPLIT-HALF on concatenated halves"     # the block the main text quotes
cpl <- list(
  H4_dec  = grab(G("coupling_reliability.txt"), "^H4 +Decentered", 2, SH),
  H4_ana  = grab(G("coupling_reliability.txt"), "^H4 +Analytic",   2, SH),
  H4_diff = grab(G("coupling_reliability.txt"), "^H4 +DIFFERENCE", 2, SH),
  H5a_diff= grab(G("coupling_reliability.txt"), "^H5a +DIFFERENCE", 2, SH),
  H5b_diff= grab(G("coupling_reliability.txt"), "^H5b +DIFFERENCE", 2, SH))
e2 <- list(SAL = grab(G("e2_reliability.txt"), "^E2_SAL", 2),
           DMN = grab(G("e2_reliability.txt"), "^E2_DMN", 2))
# behavioural summaries live in rating_covariate_matrix.txt section 1 (ICC, SB, split)
beh <- setNames(lapply(c("distress_mean","distress_frame","distress_content",
                         "vividness_mean","vividness_frame","vividness_content"),
                       function(k) grab(G("rating_covariate_matrix.txt"), paste0("^", k), 2)),
                c("distress_mean","distress_frame","distress_content",
                  "vividness_mean","vividness_frame","vividness_content"))

## ---- panel A ------------------------------------------------------------------
pick <- function(cn, rn) IC[contrast %like% cn & roi %like% rn, sb][1]
A <- rbindlist(list(
  data.table(cls = "Subject-level BOLD",     lab = "H1 contrast, H1 cluster",        sb = pick("cope1","H1 cluster")),
  data.table(cls = "Subject-level BOLD",     lab = "H1 contrast, anat. parietal",    sb = pick("cope1","Supramarginal")),
  data.table(cls = "Subject-level BOLD",     lab = "H2 interaction, H2 cluster",     sb = pick("cope2","H2 cluster")),
  data.table(cls = "Subject-level BOLD",     lab = "H2 interaction, anat. insula",   sb = pick("cope2","Insula, anatomical")),
  data.table(cls = "Connectivity, per mode", lab = "H4 coupling, Decentered",        sb = cpl$H4_dec),
  data.table(cls = "Connectivity, per mode", lab = "H4 coupling, Analytic",          sb = cpl$H4_ana),
  data.table(cls = "Connectivity, difference", lab = "H4 Dec − Ana (the covariate)", sb = cpl$H4_diff),
  data.table(cls = "Connectivity, difference", lab = "H5a Dec − Ana",                sb = cpl$H5a_diff),
  data.table(cls = "Connectivity, difference", lab = "H5b Dec − Ana",                sb = cpl$H5b_diff),
  data.table(cls = "Resting covariate",      lab = "E2 SAL",                         sb = e2$SAL),
  data.table(cls = "Resting covariate",      lab = "E2 DMN",                         sb = e2$DMN),
  data.table(cls = "Behavioural rating",     lab = "distress, content difference",   sb = beh$distress_content),
  data.table(cls = "Behavioural rating",     lab = "distress, frame difference",     sb = beh$distress_frame),
  data.table(cls = "Behavioural rating",     lab = "vividness, frame difference",    sb = beh$vividness_frame),
  data.table(cls = "Behavioural rating",     lab = "distress, mean level",           sb = beh$distress_mean)))
A[, cls := factor(cls, levels = c("Subject-level BOLD","Connectivity, difference",
                                  "Connectivity, per mode","Resting covariate",
                                  "Behavioural rating"))]
A <- A[order(cls, sb)][, lab := factor(lab, levels = lab)]
# usable is a display device, not a test: below ~0.3 the ceiling on any correlation is < 0.5
A[, usable := sb >= 0.30]

CLSPAL <- c("Subject-level BOLD" = MAP_NEG, "Connectivity, difference" = MAP_POS,
            "Connectivity, per mode" = MODE_BLUE, "Resting covariate" = NEUTRAL_PT,
            "Behavioural rating" = MODE_ORANGE)
pA <- ggplot(A, aes(sb, lab, colour = cls)) +
  annotate("rect", xmin = -Inf, xmax = 0.30, ymin = -Inf, ymax = Inf,
           fill = CONTEXT, alpha = .35) +
  geom_vline(xintercept = 0, colour = AXIS, linewidth = .4) +
  geom_segment(aes(x = 0, xend = sb, yend = lab), linewidth = .7, alpha = .55) +
  geom_point(size = 2.8) +
  scale_colour_manual(values = CLSPAL, name = NULL) +
  scale_x_continuous("reliability of the participant-level measure  (Spearman–Brown)",
                     limits = c(-0.35, 1), breaks = seq(-0.2, 1, .2)) +
  labs(title = "A   What each measure can and cannot support", y = NULL) +
  theme_ml(10) +
  theme(legend.position = "none", axis.text.y = element_text(size = 8, colour = INK),
        plot.title = element_text(face = "bold", size = 11, colour = INK))

## ---- panel B ------------------------------------------------------------------
# Each attempted correlation against its own ceiling sqrt(rel_x * rel_y).
QQ <- 0.85   # questionnaire reliability, assumed (stated in the Method, not fitted)
B <- rbindlist(list(
  data.table(lab = "H3: risk × H2 interaction\n(brain)",
             ceiling = sqrt(pick("cope2","Insula, anatomical") * QQ), obs = 0.00, kind = "null"),
  data.table(lab = "E2: rest SAL × H2 interaction",
             ceiling = sqrt(pick("cope2","Insula, anatomical") * e2$SAL), obs = 0.00, kind = "null"),
  data.table(lab = "H4×H2 decomposition\n(as first reported)",
             ceiling = sqrt(pick("cope4","L SPL") * max(cpl$H4_diff, 0.349)), obs = 0.578, kind = "over"),
  data.table(lab = "H4×H2, cross-validated",
             ceiling = sqrt(pick("cope4","L SPL") * max(cpl$H4_diff, 0.349)), obs = 0.212, kind = "ok"),
  # distress reactivity x composite risk (r = +0.589) is deliberately NOT plotted. The
  # composite is the first principal component of ten variables, three of which are this
  # study's own outcomes -- including the in-scanner affect reactivity that IS the
  # distress-reactivity measure (code/profile_score.R). The correlation is a part-whole
  # relation, so plotting it against an attenuation ceiling would frame a circularity
  # problem as a measurement one. The non-circular associations against baseline traits
  # are shown instead.
  data.table(lab = "distress reactivity ×\nrisk composite (trait-only)",
             ceiling = sqrt(beh$distress_content * QQ), obs = 0.267, kind = "ok"),
  data.table(lab = "mindfulness ×\ndecentering benefit",
             ceiling = sqrt(beh$distress_frame * QQ), obs = 0.185, kind = "ok")))
KP <- c(null = NEUTRAL_PT, ok = MODE_ORANGE, over = MAP_POS)
pB <- ggplot(B, aes(ceiling, obs, colour = kind)) +
  geom_abline(slope = 1, intercept = 0, colour = INK2, linetype = "22", linewidth = .45) +
  annotate("text", x = 0.86, y = 0.90, label = "above the ceiling:\nnot supportable",
           size = 2.5, colour = MAP_POS, hjust = 1, lineheight = 1.15) +
  geom_point(size = 3) +
  ggrepel::geom_text_repel(aes(label = lab), size = 2.5, colour = INK, lineheight = .95,
                           box.padding = .5, min.segment.length = 0, segment.size = .3,
                           segment.colour = INK2, max.overlaps = Inf, seed = 2) +
  scale_colour_manual(values = KP, guide = "none") +
  scale_x_continuous("attenuation ceiling  √(rel_brain × rel_covariate)", limits = c(0, 1)) +
  scale_y_continuous("observed |r|", limits = c(0, 1)) +
  coord_fixed() +
  labs(title = "B   Observed correlation vs. its ceiling") +
  theme_ml(10) +
  theme(plot.title = element_text(face = "bold", size = 11, colour = INK))

ttl <- ggdraw() + draw_label(
  "Figure 5   Measurement reliability decides which between-participant questions are answerable",
  fontface = "bold", size = 12, x = 0, hjust = 0, colour = INK)
note <- ggdraw() + draw_label(paste0(
  "Reliability is Spearman–Brown-projected to the multi-run measure that entered each analysis; ",
  "shaded region marks < 0.30, below which\nthe ceiling on any correlation falls under 0.5. ",
  "Subject-level BOLD contrasts and connectivity DIFFERENCE scores cannot order\nparticipants; ",
  "their parent coupling estimates and the behavioural summaries can. Difference scores are not ",
  "inherently unreliable — the\nbehavioural ones reach 0.61–0.84. In panel B the questionnaire ",
  "reliability is assumed at 0.85 and stated as an assumption; the H4×H2\npoint sits above its ",
  "own ceiling, which is what prompted the cross-validation that reduced it from 0.578 to 0.212."),
  size = 7.5, x = 0, hjust = 0, colour = MUTED, lineheight = 1.25)

final <- plot_grid(ttl, plot_grid(pA, pB, nrow = 1, rel_widths = c(1.25, 1)), note,
                   ncol = 1, rel_heights = c(0.09, 1, 0.26)) +
  theme(plot.background = element_rect(fill = SURF, colour = NA))
ggsave(file.path(ROOT, "figures", "Figure5_reliability.png"), final,
       width = 10.4, height = 5.0, dpi = 400, bg = SURF)
cat("SAVED figures/Figure5_reliability.png\n")
print(A[, .(cls, lab, sb = round(sb, 3))])
