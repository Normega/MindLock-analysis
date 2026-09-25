#!/usr/bin/env Rscript
# =============================================================================
# leida_task_analysis.R — LEiDA occupancy contrast, Decentered vs Analytic
#
# EXPLORATORY AND UNREGISTERED. Added after the confirmatory analyses were
# complete and after the H4 reversal was known. See LEiDA_plan.md.
#
# Clustering is done on the POOLED TASK eigenvectors (both modes, all
# participants), as in the source paper — the resting data were used only to
# validate the implementation (D8), not to define the states.
#
# Decisions applied, all locked before this script was run (LEiDA_plan.md):
#   D2 band 0.04-0.07 Hz    D3 window = genmaint (primary)
#   D4 k = 4 primary, k = 8 secondary, k = 4..8 reported
#   D5 fractional occupancy primary, lifetime secondary
#   D6 fo ~ Mode + (1|ParticipantID) per state, Bonferroni across the k states
#   D7 a priori substate = the one whose positive community is most SMN+SAL
#   D9 all 90 parcels primary
#
# Writes: group/leida/task_results.txt , task_occupancy.csv
#         figures/LEiDA_task.png
# =============================================================================

suppressPackageStartupMessages({
  library(data.table); library(RNifti); library(lmerTest); library(ggplot2)
})
ROOT <- Sys.getenv("MINDLOCK_ROOT", unset = "/media/normega/BigStore/Mindlock")
source(file.path(ROOT, "code", "leida_core.R"))
OUTD <- file.path(ROOT, "group", "leida")
FIGD <- file.path(ROOT, "figures")
TR <- 0.8; NSTART <- 20L; KS <- 4:8; K_PRIMARY <- 4L

con <- file(file.path(OUTD, "task_results.txt"), "w"); sink(con, split = TRUE)
cat("LEiDA — Decentered vs Analytic occupancy (EXPLORATORY, unregistered)\n")
cat("Generated:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("Band 0.04-0.07 Hz | window genmaint | AAL-90 | TR", TR, "s\n")
cat("Clustering on pooled task eigenvectors (both modes).\n\n")

## ---- parcel -> network mapping, on the TASK grid -----------------------------
aal  <- readNifti(file.path(ROOT, "Atlas", "aal90", "aal90_cov.nii.gz"))
nets <- c("SAL", "ECN", "SMN", "DMN", "VIS")
netimg <- lapply(nets, function(n)
  readNifti(file.path(ROOT, "group", "connectivity", "masks",
                      sprintf("net_%s_cov.nii.gz", n))) > 0.5)
names(netimg) <- nets
parcel_net <- sapply(1:90, function(i) {
  sel <- aal == i
  if (!any(sel)) return(NA_character_)
  ov <- sapply(nets, function(n) sum(netimg[[n]][sel]))
  if (max(ov) == 0) "unassigned" else nets[which.max(ov)]
})

## ---- eigenvectors, Hilbert applied PER CONTIGUOUS BLOCK ----------------------
files <- sort(Sys.glob(file.path(OUTD, "segments", "genmaint", "*.tsv")))
cat(sprintf("subject x mode files: %d\n", length(files)))
pcols <- paste0("P", sprintf("%03d", 1:90), "_med")

t0 <- Sys.time()
per <- lapply(files, function(f) {
  D <- fread(f)
  evs <- lapply(split(seq_len(nrow(D)), D$block), function(idx) {
    M <- as.matrix(D[idx, ..pcols])
    if (nrow(M) < 8L) return(NULL)          # too short to survive edge trimming
    run_eigenvectors(M, edge = 1L)$EV
  })
  do.call(rbind, Filter(Negate(is.null), evs))
})
bn   <- sub("\\.tsv$", "", basename(files))
sid  <- sub("_(Decentered|Analytic)$", "", bn)
mode <- sub("^.*_", "", bn)
EV   <- do.call(rbind, per)
n_ev <- sapply(per, nrow)
SID  <- rep(sid, n_ev); MODE <- rep(mode, n_ev)
cat(sprintf("eigenvectors: %d x %d  (%.1f s)\n", nrow(EV), ncol(EV),
            as.numeric(difftime(Sys.time(), t0, units = "secs"))))
cat(sprintf("participants: %d | TRs per participant x mode: median %d\n\n",
            length(unique(sid)), median(n_ev)))

## ---- per-k analysis ----------------------------------------------------------
allres <- list(); occ_all <- list(); centres <- list()
for (K in KS) {
  km <- leida_cluster(EV, K, nstart = NSTART)
  sil <- simplified_silhouette_blocked(EV, km)

  # label each state by its positively-loading community
  lab <- sapply(seq_len(K), function(s) {
    v <- km$centers[s, ]; pos <- which(v > 0)
    if (!length(pos)) return("GLOBAL")
    tb <- sort(table(parcel_net[pos]), decreasing = TRUE)
    tb <- tb[tb >= max(2, 0.2 * length(pos))]
    if (!length(tb)) "mixed" else paste(names(tb), collapse = "-")
  })
  # D7: a priori substate = strongest SMN+SAL representation in the positive community
  smnsal_score <- sapply(seq_len(K), function(s) {
    pos <- which(km$centers[s, ] > 0)
    if (!length(pos)) return(0)
    sum(parcel_net[pos] %in% c("SMN", "SAL")) / length(pos)
  })
  apriori <- which.max(smnsal_score)

  # occupancy and lifetime per participant x mode
  o <- rbindlist(lapply(seq_along(files), function(i) {
    idx <- which(SID == sid[i] & MODE == mode[i])
    cl <- km$cluster[idx]
    data.table(subject = sid[i], mode = mode[i], state = seq_len(K),
               fo = occupancy(cl, K), lt = lifetimes(cl, K, TR))
  }))
  o[, `:=`(k = K, label = lab[state], apriori = state == apriori)]
  occ_all[[as.character(K)]] <- o
  centres[[as.character(K)]] <- data.table(k = K, state = rep(seq_len(K), each = 90),
                                           parcel = rep(1:90, K),
                                           loading = as.vector(t(km$centers)),
                                           net = rep(parcel_net, K))

  cat(sprintf("=== k = %d %s(silhouette %.4f) ===\n", K,
              if (K == K_PRIMARY) "[PRIMARY] " else "", sil))
  res <- rbindlist(lapply(seq_len(K), function(s) {
    d <- o[state == s]
    d[, mode := factor(mode, levels = c("Analytic", "Decentered"))]
    m  <- lmer(fo ~ mode + (1 | subject), data = d)
    cf <- summary(m)$coefficients["modeDecentered", ]
    ci <- tryCatch(confint(m, "modeDecentered", method = "Wald")[1, ], error = function(e) c(NA, NA))
    dz <- {x <- dcast(d, subject ~ mode, value.var = "fo"); dd <- x$Decentered - x$Analytic
           mean(dd) / sd(dd)}
    data.table(k = K, state = s, label = lab[s], apriori = s == apriori,
               fo_A = d[mode == "Analytic", mean(fo)], fo_D = d[mode == "Decentered", mean(fo)],
               b = cf[1], ci_lo = ci[1], ci_hi = ci[2], t = cf[4], p = cf[5], dz = dz)
  }))
  res[, p_bonf := pmin(1, p * K)]
  allres[[as.character(K)]] <- res
  cat("  state  label                fo(Ana)  fo(Dec)        b        95% CI          t       p   p_bonf     dz\n")
  for (i in seq_len(nrow(res))) with(res[i], cat(sprintf(
    "  %5d  %-18s%s %7.3f  %7.3f  %+8.4f  [%+.3f,%+.3f]  %+6.2f  %6.4f  %6.4f  %+5.2f\n",
    state, label, ifelse(apriori, "*", " "), fo_A, fo_D, b, ci_lo, ci_hi, t, p, p_bonf, dz)))
  cat("  * = a priori SMN/SAL substate (D7)\n\n")
}

RES <- rbindlist(allres); OCC <- rbindlist(occ_all)
fwrite(OCC, file.path(OUTD, "task_occupancy.csv"))
fwrite(RES, file.path(OUTD, "task_results.csv"))

cat("=== A PRIORI SMN/SAL SUBSTATE ACROSS k (D7) ===\n")
ap <- RES[apriori == TRUE]
cat("   k  label                fo(Ana)  fo(Dec)        b       t       p   p_bonf     dz\n")
for (i in seq_len(nrow(ap))) with(ap[i], cat(sprintf(
  "  %2d  %-18s %7.3f  %7.3f  %+8.4f  %+6.2f  %6.4f  %6.4f  %+5.2f\n",
  k, label, fo_A, fo_D, b, t, p, p_bonf, dz)))

cat("\n=== Any state surviving Bonferroni at its own k ===\n")
sig <- RES[p_bonf < .05]
if (!nrow(sig)) cat("  none.\n") else print(sig[, .(k, state, label, b = round(b, 4),
                                                    p = round(p, 4), p_bonf = round(p_bonf, 4),
                                                    dz = round(dz, 2))], row.names = FALSE)

cat("\n=== Interpretation guards ===\n")
cat("* EXPLORATORY and unregistered. Cannot rescue H5a; at best it explains the H5a null.\n")
cat("* Silhouette is low across all k (LEiDA substates partition a continuum), so the\n")
cat("  k decision is weakly determined. Results are reported across k = 4..8 for that reason.\n")
cat("* Blocks are 54 s; the 0.04-0.07 Hz band gives ~2.2-3.8 cycles per block. Phase\n")
cat("  estimates are correspondingly coarser than in a 5-min continuous acquisition.\n")
cat("* AAL is linear-MNI, the data MNI152NLin2009cAsym — same template approximation\n")
cat("  already accepted for CAREN (deviations C6).\n")
sink(); close(con)

## ---- figure ------------------------------------------------------------------
BLUE <- "#2a78d6"; ORNG <- "#eb6834"; SURF <- "#fcfcfb"
INK <- "#0b0b0b"; INK2 <- "#52514e"; MUTED <- "#898781"; GRID <- "#e1e0d9"; AXIS <- "#c3c2b7"
th <- theme_minimal(base_size = 11, base_family = "sans") +
  theme(plot.background = element_rect(fill = SURF, colour = NA),
        panel.background = element_rect(fill = SURF, colour = NA),
        panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = GRID, linewidth = 0.3),
        axis.line = element_line(colour = AXIS, linewidth = 0.3),
        axis.text = element_text(colour = INK2), axis.title = element_text(colour = INK2),
        plot.title = element_text(colour = INK, face = "bold"),
        plot.subtitle = element_text(colour = INK2, size = 9.5),
        strip.text = element_text(colour = INK, face = "bold", size = 8),
        legend.title = element_blank(), legend.position = "top",
        legend.justification = "left")

cp <- centres[[as.character(K_PRIMARY)]]
labp <- allres[[as.character(K_PRIMARY)]]
cp[, st := factor(state, labels = sprintf("S%d  %s%s", labp$state, labp$label,
                                          ifelse(labp$apriori, " *", "")))]
p1 <- ggplot(cp, aes(parcel, loading, fill = loading > 0)) +
  geom_col(width = 1) +
  scale_fill_manual(values = c(`TRUE` = ORNG, `FALSE` = "#c9c8c2"), guide = "none") +
  facet_wrap(~st, ncol = 4) +
  labs(title = sprintf("A   Task substates at k = %d (primary)", K_PRIMARY),
       subtitle = "Leading-eigenvector loading per AAL-90 parcel; orange = the positively-loading community. * = a priori SMN/SAL substate.",
       x = "AAL-90 parcel", y = "loading") + th

od <- OCC[k == K_PRIMARY]
od[, st := factor(state, labels = sprintf("S%d %s%s", labp$state, labp$label,
                                          ifelse(labp$apriori, " *", "")))]
od[, mode := factor(mode, levels = c("Analytic", "Decentered"))]
p2 <- ggplot(od, aes(mode, fo, colour = mode)) +
  geom_line(aes(group = subject), colour = MUTED, alpha = .25, linewidth = .25) +
  stat_summary(fun = mean, geom = "point", size = 3) +
  stat_summary(fun.data = mean_se, geom = "errorbar", width = .12, linewidth = .8) +
  scale_colour_manual(values = c(Analytic = BLUE, Decentered = ORNG), guide = "none") +
  facet_wrap(~st, ncol = 4, scales = "free_y") +
  labs(title = "B   Fractional occupancy by mode",
       subtitle = "One line per participant; point = group mean +/- SE.",
       x = NULL, y = "fractional occupancy") + th

ap2 <- RES[apriori == TRUE]
p3 <- ggplot(ap2, aes(factor(k), b)) +
  geom_hline(yintercept = 0, colour = INK, linewidth = .4) +
  geom_errorbar(aes(ymin = ci_lo, ymax = ci_hi), width = 0, linewidth = .8, colour = BLUE) +
  geom_point(size = 2.6, colour = BLUE) +
  labs(title = "C   A priori SMN/SAL substate across k",
       subtitle = "Decentered - Analytic occupancy; point = b, bar = 95% CI.",
       x = "number of states (k)", y = "b (Dec - Ana)") + th

g <- gridExtra::arrangeGrob(p1, p2, p3, nrow = 3, heights = c(1, 1, 0.8))
ggsave(file.path(FIGD, "LEiDA_task.png"), g, width = 11, height = 11, dpi = 200, bg = SURF)
cat("\nwrote group/leida/task_results.{txt,csv}, task_occupancy.csv, figures/LEiDA_task.png\n")
