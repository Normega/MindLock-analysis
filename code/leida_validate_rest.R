#!/usr/bin/env Rscript
# =============================================================================
# leida_validate_rest.R — VALIDATION GATE for the LEiDA implementation
#
# Per LEiDA_plan.md §5, no task result is interpretable until the implementation
# is shown to recover a canonical substate repertoire from resting-state data.
# This script is that check. It tests:
#   1. sign convention applied consistently (no mirror-image state pairs)
#   2. fractional occupancies sum to 1 within participant
#   3. the recovered states correspond to recognisable networks
#   4. silhouette across k = 2..20, to inform the k decision (D4)
#
# Reads : group/leida/parcel_ts_rest/bp0.04-0.07/*.tsv   (49 participants)
#         Atlas/aal90_rest/aal90_cov.nii.gz
#         group/connectivity/masks_rest/net_*_cov.nii.gz
# Writes: group/leida/rest_validation.txt , figures/LEiDA_rest_validation.png
#         group/leida/rest_states.rds
# =============================================================================

suppressPackageStartupMessages({
  library(data.table); library(RNifti); library(ggplot2)
})
ROOT <- Sys.getenv("MINDLOCK_ROOT", unset = "/media/normega/BigStore/Mindlock")
source(file.path(ROOT, "code", "leida_core.R"))
OUTD <- file.path(ROOT, "group", "leida"); dir.create(OUTD, showWarnings = FALSE, recursive = TRUE)
FIGD <- file.path(ROOT, "figures");        dir.create(FIGD, showWarnings = FALSE, recursive = TRUE)

KMAX   <- 20L
NSTART <- 10L
TR     <- 0.8

con <- file(file.path(OUTD, "rest_validation.txt"), "w"); sink(con, split = TRUE)
cat("LEiDA — resting-state validation gate\n")
cat("Generated:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("R:", R.version.string, "\n")
cat("Band 0.04-0.07 Hz, AAL-90, TR", TR, "s\n\n")

## ---- 1. parcel -> network mapping (for interpreting the states) -------------
aal  <- readNifti(file.path(ROOT, "Atlas", "aal90_rest", "aal90_cov.nii.gz"))
nets <- c("SAL", "ECN", "SMN", "DMN", "VIS")
netimg <- lapply(nets, function(n)
  readNifti(file.path(ROOT, "group", "connectivity", "masks_rest",
                      sprintf("net_%s_cov.nii.gz", n))) > 0.5)
names(netimg) <- nets

parcel_net <- sapply(1:90, function(i) {
  sel <- aal == i
  if (!any(sel)) return(NA_character_)
  ov <- sapply(nets, function(n) sum(netimg[[n]][sel]))
  if (max(ov) == 0) "unassigned" else nets[which.max(ov)]
})
cat("Parcel-to-network assignment (max overlap with CAREN networks):\n")
print(table(parcel_net, useNA = "ifany"))
cat("\n")

## ---- 2. eigenvectors per participant ----------------------------------------
files <- sort(Sys.glob(file.path(OUTD, "parcel_ts_rest", "bp0.04-0.07", "*_run-1.tsv")))
cat(sprintf("participants with usable resting data: %d\n", length(files)))
stopifnot(length(files) > 0)

t0 <- Sys.time()
per <- lapply(files, function(f) {
  M <- as.matrix(fread(f, select = paste0("P", sprintf("%03d", 1:90), "_med")))
  run_eigenvectors(M, edge = 1L)$EV
})
subj <- sub("_run-1\\.tsv$", "", basename(files))
EV   <- do.call(rbind, per)
sid  <- rep(subj, sapply(per, nrow))
cat(sprintf("eigenvectors: %d x %d  (%.1f s)\n\n", nrow(EV), ncol(EV),
            as.numeric(difftime(Sys.time(), t0, units = "secs"))))

## ---- 3. sign-convention check ------------------------------------------------
pos_frac <- rowMeans(EV > 0)
cat("CHECK 1 — sign convention (LEiDA: most elements negative)\n")
cat(sprintf("  proportion of eigenvectors with >50%% positive elements: %.4f  (expect 0)\n",
            mean(pos_frac > 0.5)))
cat(sprintf("  mean proportion positive per eigenvector: %.3f\n\n", mean(pos_frac)))

## ---- 4. k sweep --------------------------------------------------------------
cat("CHECK 4 — silhouette across k (simplified, centroid-based)\n")
cat("   k   silhouette   smallest state occupancy\n")
sw <- rbindlist(lapply(2:KMAX, function(k) {
  km <- leida_cluster(EV, k, nstart = NSTART)
  s  <- simplified_silhouette_blocked(EV, km)
  fo <- tabulate(km$cluster, nbins = k) / length(km$cluster)
  cat(sprintf("  %2d      %+.4f        %.4f\n", k, s, min(fo)))
  data.table(k = k, sil = s, min_fo = min(fo))
}))
best <- sw[which.max(sil)]
cat(sprintf("\n  peak silhouette at k = %d (%.4f)\n\n", best$k, best$sil))

## ---- 5. states at k = 8 (the source paper's solution) ------------------------
K <- 8L
km <- leida_cluster(EV, K, nstart = NSTART)
saveRDS(list(km = km, sid = sid, parcel_net = parcel_net, sweep = sw),
        file.path(OUTD, "rest_states.rds"))

cat(sprintf("CHECK 3 — network character of each state (k = %d)\n", K))
cat("  state  occupancy  n_pos  dominant networks among positively-loading parcels\n")
for (s in seq_len(K)) {
  v <- km$centers[s, ]
  fo <- mean(km$cluster == s)
  pos <- which(v > 0)
  if (!length(pos)) { lab <- "(global: no positive community)" }
  else {
    tb <- sort(table(parcel_net[pos]), decreasing = TRUE)
    lab <- paste(sprintf("%s(%d)", names(tb), as.integer(tb)), collapse = " ")
  }
  cat(sprintf("  %5d     %.3f    %4d  %s\n", s, fo, length(pos), lab))
}

## ---- 6. occupancy sums to 1 --------------------------------------------------
occ <- rbindlist(lapply(unique(sid), function(s) {
  cl <- km$cluster[sid == s]
  data.table(subject = s, state = seq_len(K), fo = occupancy(cl, K),
             lt = lifetimes(cl, K, TR))
}))
tot <- occ[, .(total = sum(fo)), by = subject]
cat(sprintf("\nCHECK 2 — fractional occupancy sums to 1 within participant\n"))
cat(sprintf("  range of per-participant totals: [%.6f, %.6f]  (expect exactly 1)\n",
            min(tot$total), max(tot$total)))
fwrite(occ, file.path(OUTD, "rest_occupancy.csv"))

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
        strip.text = element_text(colour = INK, face = "bold", size = 8))

p1 <- ggplot(sw, aes(k, sil)) +
  geom_line(colour = BLUE, linewidth = 0.8) +
  geom_point(colour = BLUE, size = 2) +
  geom_point(data = sw[k == K], colour = ORNG, size = 3.4) +
  annotate("text", x = K, y = sw[k == K, sil], label = "  k = 8 (source)",
           hjust = 0, size = 3.2, colour = ORNG, fontface = "bold") +
  scale_x_continuous(breaks = seq(2, KMAX, 2)) +
  labs(title = "A   Clustering quality across k",
       subtitle = "Simplified (centroid-based) silhouette. Higher = better separated.",
       x = "number of states (k)", y = "silhouette") + th

st <- rbindlist(lapply(seq_len(K), function(s)
  data.table(state = sprintf("S%d (FO %.2f)", s, mean(km$cluster == s)),
             parcel = 1:90, loading = km$centers[s, ], net = parcel_net)))
p2 <- ggplot(st, aes(parcel, loading, fill = loading > 0)) +
  geom_col(width = 1) +
  scale_fill_manual(values = c(`TRUE` = ORNG, `FALSE` = "#c9c8c2"), guide = "none") +
  facet_wrap(~state, ncol = 4) +
  labs(title = "B   Recovered substates at k = 8",
       subtitle = "Leading-eigenvector loading per AAL-90 parcel; orange = the positively-loading community that defines each state.",
       x = "AAL-90 parcel", y = "loading") + th

g <- gridExtra::arrangeGrob(p1, p2, nrow = 2, heights = c(1, 1.5))
ggsave(file.path(FIGD, "LEiDA_rest_validation.png"), g,
       width = 11, height = 8.5, dpi = 200, bg = SURF)
cat("\nwrote group/leida/rest_validation.txt, rest_states.rds, rest_occupancy.csv\n")
cat("      figures/LEiDA_rest_validation.png\n")
