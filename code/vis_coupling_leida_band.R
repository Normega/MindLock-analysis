#!/usr/bin/env Rscript
# =============================================================================
# vis_coupling_leida_band.R — does VISUAL coupling rise under decentering in the
# band and window where the LEiDA visual effect lives?
#
#   Rscript code/vis_coupling_leida_band.R
#
# THE QUESTION. Three results about decentering and vision currently point different
# ways: ratings are MORE vivid (dz = +0.85), the LEiDA visual substate is occupied MORE
# (dz = +0.43 to +0.50), and mean visual-cortex ACTIVATION is LOWER (CAREN VIS enriched
# 2.24x in Analytic > Decentered and 0.12x in the reverse; see make_fig_frame.R).
#
# A top-down amplification account reconciles them: visual cortex need not be more
# active if it is more strongly driven by, or integrated with, control systems. That
# account predicts higher VIS coupling under decentering.
#
# WHY THE EXISTING TABLES DO NOT ANSWER IT. H4/H5 and the 21-pair exploratory table were
# computed at 0.01-0.1 Hz over MAINTENANCE blocks. LEiDA used 0.04-0.07 Hz over
# GENERATION+MAINTENANCE (LEiDA_plan.md D2, D3). Reading "all four ECN pairings with
# salience or visual networks were null" as a refutation of the top-down account compares
# a different band over a different window, which is the same mistake as reading the frame
# map's occipital cluster as support for the LEiDA result.
#
# WHAT THIS DOES. Rebuilds network time series from the LEiDA segment files themselves --
# already band-limited to 0.04-0.07 Hz and already restricted to genmaint -- so band and
# window match the LEiDA analysis exactly. AAL-90 parcels are aggregated to the five CAREN
# networks using the SAME parcel->network mapping leida_task_analysis.R uses. Coupling is
# Fisher-z of the within-block correlation, averaged over blocks, then tested with the same
# model H4/H5 used: z ~ Mode + (1 | Participant).
#
# LIMIT, stated because it bounds what the answer can settle: this aggregates anatomical
# AAL parcels by winner-take-all network membership, whereas H4/H5 took the median over
# CAREN voxel masks. It is the right comparison for LEiDA, not a restatement of H4/H5, and
# a null here is a null for the top-down account IN THIS BAND AND WINDOW.
#
# Writes: group/leida/vis_coupling_leida_band.txt
# =============================================================================
suppressPackageStartupMessages({
  library(data.table); library(RNifti); library(lmerTest)
})
ROOT <- Sys.getenv("MINDLOCK_ROOT", unset = "/media/normega/BigStore/Mindlock")
OUTD <- file.path(ROOT, "group", "leida")
con <- file(file.path(OUTD, "vis_coupling_leida_band.txt"), "w"); sink(con, split = TRUE)

cat("Visual coupling under decentering, in LEiDA's band (0.04-0.07 Hz) and window (genmaint)\n")
cat("EXPLORATORY, unregistered. Generated:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")

## ---- parcel -> network, identical to leida_task_analysis.R --------------------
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
cat("parcels per network:\n"); print(table(parcel_net))
cat("\n")

## ---- per subject x mode: network series, then within-block coupling -----------
files <- sort(Sys.glob(file.path(OUTD, "segments", "genmaint", "*.tsv")))
pcols <- paste0("P", sprintf("%03d", 1:90), "_med")
pairs <- t(combn(nets, 2))

Z <- rbindlist(lapply(files, function(f) {
  D  <- fread(f)
  bn <- sub("\\.tsv$", "", basename(f))
  sid <- sub("_(Decentered|Analytic)$", "", bn); md <- sub("^.*_", "", bn)
  M  <- as.matrix(D[, ..pcols])
  # network series = median across that network's parcels, matching the median-across-
  # voxels rule extract_network_ts.py uses for the CAREN masks
  NT <- sapply(nets, function(n) {
    idx <- which(parcel_net == n)
    if (!length(idx)) return(rep(NA_real_, nrow(M)))
    apply(M[, idx, drop = FALSE], 1, median)
  })
  # correlate WITHIN block, then average over blocks in Fisher-z. Concatenating blocks
  # would put the between-block steps into the correlation, which are task transitions,
  # not coupling.
  per_block <- lapply(split(seq_len(nrow(D)), D$block), function(idx) {
    if (length(idx) < 8L) return(NULL)
    r <- suppressWarnings(cor(NT[idx, , drop = FALSE]))
    data.table(pair = paste(pairs[, 1], pairs[, 2], sep = ":"),
               z = atanh(pmin(pmax(r[cbind(pairs[, 1], pairs[, 2])], -.999), .999)))
  })
  pb <- rbindlist(Filter(Negate(is.null), per_block))
  pb[, .(z = mean(z, na.rm = TRUE)), by = pair][, `:=`(subject = sid, mode = md)]
}))
cat(sprintf("subject x mode files: %d | participants: %d\n\n",
            length(files), uniqueN(Z$subject)))

## ---- same model as H4/H5 -------------------------------------------------------
res <- rbindlist(lapply(unique(Z$pair), function(p) {
  d <- Z[pair == p]
  d[, mode := factor(mode, levels = c("Analytic", "Decentered"))]
  m  <- lmer(z ~ mode + (1 | subject), data = d)
  cf <- summary(m)$coefficients["modeDecentered", ]
  w  <- dcast(d, subject ~ mode, value.var = "z")
  dd <- w$Decentered - w$Analytic
  data.table(pair = p, b = cf[1], t = cf[4], p = cf[5],
             dz = mean(dd, na.rm = TRUE) / sd(dd, na.rm = TRUE))
}))
res[, p_fdr := p.adjust(p, "fdr")]
setorder(res, -b)
cat("=== All 10 network pairs, Decentered - Analytic (FDR across the 10) ===\n")
print(res[, .(pair, b = round(b, 4), t = round(t, 2),
              p = round(p, 4), p_fdr = round(p_fdr, 4), dz = round(dz, 2))])

cat("\n=== The four VIS pairs, which are what the top-down account predicts ===\n")
print(res[grepl("VIS", pair)][order(-b), .(pair, b = round(b, 4), t = round(t, 2),
                                           p = round(p, 4), p_fdr = round(p_fdr, 4),
                                           dz = round(dz, 2))])

vis <- res[grepl("VIS", pair)]
cat(sprintf("\nVIS pairs surviving FDR: %d of 4. Largest |dz| among them: %.2f\n",
            vis[p_fdr < .05, .N], vis[which.max(abs(dz)), abs(dz)]))
cat(paste0("\nRead this against the LEiDA visual substate effect (dz = +0.43 at k = 4), which\n",
           "was computed on the SAME files, band and window.\n"))
sink(); close(con)
