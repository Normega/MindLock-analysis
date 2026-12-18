#!/usr/bin/env Rscript
# =============================================================================
# H4xH2_coupling_differentiation.R — EXPLORATORY, unregistered
#
# Question: is the individual magnitude of the H4 connectivity effect (greater
# prefrontal DMN-ECN coupling under decentering) associated with the individual
# magnitude of the H2 activation effect (greater reactivity under Analytic than
# Decentered)? I.e. are the two findings two faces of the same person-level
# phenomenon, or independent?
#
# SIGN CONVENTIONS -- stated explicitly because both are differences:
#   conn_diff  = z(Decentered) - z(Analytic)  for DMN_pfc:ECN_pfc
#                POSITIVE = the H4 effect (more coupling when decentered)
#   cope2      = [Sui-Neu]_Dec - [Sui-Neu]_Ana   (the first-level interaction)
#   diff_AmD   = -cope2 = [Sui-Neu]_Ana - [Sui-Neu]_Dec
#                POSITIVE = the H2 effect (more reactivity when analytic)
#   => a POSITIVE correlation means "more coupling increase goes with more
#      activation differentiation", i.e. the two effects travel together.
#
# ROIs. Anatomical ROIs are INDEPENDENT of the H2 selection contrast and carry
# the inference. The functional H2 cluster is reported too but is flagged: it was
# selected on the group mean of the same cope, which biases its magnitude (the
# between-subject correlation with an external variable is far less affected, but
# it is not clean, and this project's convention is to flag it -- see
# roi_covariate.sh).
#
# MOTION CONTROL. Head motion inflates both activation variance and connectivity,
# so mean framewise displacement is partialled out. This is the same class of
# confound that made E1 uninterpretable; it is checked here up front rather than
# discovered afterwards.
#
# Writes: group/H4xH2_coupling_differentiation.txt , figures/H4xH2.png
# =============================================================================

suppressPackageStartupMessages({
  library(data.table); library(RNifti); library(ggplot2)
})
ROOT <- Sys.getenv("MINDLOCK_ROOT", unset = "/media/normega/BigStore/Mindlock")
FSLDIR <- Sys.getenv("FSLDIR", unset = path.expand("~/fsl"))
fsl <- function(...) system(paste(file.path(FSLDIR, "share/fsl/bin", ...)), ignore.stdout = TRUE)
V <- "A"; TMP <- file.path(tempdir(), "h4h2"); dir.create(TMP, showWarnings = FALSE)

## ---- 1. per-subject H4 connectivity difference -------------------------------
cl <- fread(file.path(ROOT, "group", "connectivity", "connectivity_long.csv"))
h4 <- cl[hypothesis == "H4" & window == "maint" & signal == "med" & content == "all"]
w  <- dcast(h4, subject ~ mode, value.var = "z")
w[, conn_diff := Decentered - Analytic]

## ---- 2. mean framewise displacement per subject ------------------------------
# Confound files are headerless, so framewise_displacement must be taken by index.
# CORRECTED 2026-07-31: this read column 12, correct for the old 18-column files but
# WRONG since rot_z and rot_z_derivative1 were inserted at positions 11-12 on
# 2026-07-28. Column 12 is now rot_z_derivative1, a near-zero-mean derivative, so
# "mean FD" came out as 0.0000 mm and the FD partialling did nothing. The layout is
# fixed in C4_Create_FSL_EVs.R / make_rest_confounds.R:
#   1-12 trans_{x,y,z} + rot_{x,y,z}, each with _derivative1
#   13 csf   14 framewise_displacement   15-20 a_comp_cor_00..05
FD_COL <- 14L
w[, fd := sapply(subject, function(s) {
  f <- Sys.glob(file.path(ROOT, "FSL", "confounds", s, paste0(s, "_run-*_confounds.txt")))
  if (!length(f)) return(NA_real_)
  mean(sapply(f, function(x) {
    d <- fread(x)
    if (ncol(d) < FD_COL) stop("confound file ", x, " has ", ncol(d),
                               " columns; expected >= ", FD_COL)
    mean(d[[FD_COL]], na.rm = TRUE)
  }), na.rm = TRUE)
})]
# Guard: FD is a distance in mm — strictly non-negative, and group means fall around
# 0.1-0.5 mm. Anything outside that means the column index has drifted again.
if (any(is.na(w$fd)) || min(w$fd) < 0 || mean(w$fd) < 0.02 || mean(w$fd) > 2) {
  stop(sprintf("column %d does not look like framewise_displacement (mean %.4f, min %.4f) — check the confound layout",
               FD_COL, mean(w$fd, na.rm = TRUE), min(w$fd, na.rm = TRUE)))
}

## ---- 3. ROI masks on the analysis grid ---------------------------------------
HO  <- file.path(FSLDIR, "data/atlases/HarvardOxford/HarvardOxford-cort-maxprob-thr25-2mm.nii.gz")
REF <- file.path(ROOT, "group", V, "H1_SuiVsNeu", "cope4d.nii.gz")
GM  <- file.path(ROOT, "group", V, "group_mask.nii.gz")
# HO maxprob labels are XML index + 1
ROIS <- list(INS = 2, OPE = c(41, 42, 43), OCC = c(22, 23, 40, 48))
for (nm in names(ROIS)) {
  idx <- ROIS[[nm]]
  parts <- file.path(TMP, paste0(nm, "_", seq_along(idx)))
  for (j in seq_along(idx))
    fsl(sprintf("fslmaths %s -thr %d -uthr %d -bin %s", HO, idx[j], idx[j], parts[j]))
  cmd <- paste0("fslmaths ", parts[1], if (length(parts) > 1)
    paste0(" -add ", paste(parts[-1], collapse = " -add ")) else "", " -bin ", file.path(TMP, paste0(nm, "_std")))
  fsl(cmd)
  fsl(sprintf("flirt -in %s -ref %s -applyxfm -usesqform -interp nearestneighbour -out %s",
              file.path(TMP, paste0(nm, "_std")), REF, file.path(TMP, nm)))
  fsl(sprintf("fslmaths %s -thr 0.5 -bin -mas %s %s", file.path(TMP, nm), GM, file.path(TMP, nm)))
}
# functional H2 cluster (circular -- flagged)
source(file.path(ROOT, "code", "corrp_threshold.R"))
NPERM <- 5000; THR <- corrp_thr(NPERM)
fsl(sprintf("fslmaths %s -thr %.6f -bin %s",
            file.path(ROOT, "group", V, "H2_DecVsAnal", "H2_DecVsAnal_tfce_corrp_tstat2.nii.gz"),
            THR, file.path(TMP, "H2FUNC")))

## ---- 4. per-subject mean cope2 in each ROI -----------------------------------
masks <- lapply(c("INS", "OPE", "OCC", "H2FUNC"), function(n)
  readNifti(file.path(TMP, paste0(n, ".nii.gz"))) > 0.5)
names(masks) <- c("INS", "OPE", "OCC", "H2FUNC")
cat(sprintf("ROI sizes (voxels): %s\n\n",
            paste(sprintf("%s=%d", names(masks), sapply(masks, sum)), collapse = "  ")))

ext <- rbindlist(lapply(w$subject, function(s) {
  f <- file.path(ROOT, "fsl_results", V, s, "fe", "cope2.feat", "cope1.nii.gz")
  if (!file.exists(f)) return(NULL)
  img <- readNifti(f)
  as.data.table(c(list(subject = s), lapply(masks, function(m) mean(img[m]))))
}))
D <- merge(w[, .(subject, conn_diff, fd)], ext, by = "subject")
# differentiation, signed so that POSITIVE = the observed H2 direction
for (n in names(masks)) D[[paste0("diff_", n)]] <- -D[[n]]

out <- file.path(ROOT, "group", "H4xH2_coupling_differentiation.txt")
con <- file(out, "w"); sink(con, split = TRUE)
cat("H4 connectivity effect x H2 activation differentiation — EXPLORATORY, unregistered\n")
cat("Generated:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("Variant", V, "| N =", nrow(D), "\n\n")
cat("conn_diff = z(Dec) - z(Ana), DMN_pfc:ECN_pfc  (POSITIVE = the H4 effect)\n")
cat("diff_*    = -cope2 in ROI                     (POSITIVE = the H2 effect, Ana > Dec)\n")
cat("=> POSITIVE r means the two effects travel together within a person.\n\n")
cat(sprintf("conn_diff: mean %+.4f (sd %.4f)   mean FD: %.4f mm (sd %.4f)\n\n",
            mean(D$conn_diff), sd(D$conn_diff), mean(D$fd, na.rm = TRUE), sd(D$fd, na.rm = TRUE)))

## ---- 5. correlations ---------------------------------------------------------
lab <- c(INS = "Insula (anatomical)", OPE = "Operculum F/C/P (anatomical)",
         OCC = "Occipital (anatomical)", H2FUNC = "H2 cluster (FUNCTIONAL - circular)")
cat("=== Zero-order and motion-partialled correlations ===\n")
cat("  ROI                              r        95% CI          p    | partial r (FD)     p\n")
res <- rbindlist(lapply(names(masks), function(n) {
  y <- D[[paste0("diff_", n)]]; x <- D$conn_diff
  ct <- cor.test(x, y)
  ok <- !is.na(D$fd)
  rp <- cor.test(resid(lm(x[ok] ~ D$fd[ok])), resid(lm(y[ok] ~ D$fd[ok])))
  cat(sprintf("  %-30s %+.3f  [%+.2f,%+.2f]  %.4f  |  %+.3f  %.4f\n",
              lab[n], ct$estimate, ct$conf.int[1], ct$conf.int[2], ct$p.value,
              rp$estimate, rp$p.value))
  data.table(roi = n, label = lab[n], r = ct$estimate, lo = ct$conf.int[1],
             hi = ct$conf.int[2], p = ct$p.value, r_partial = rp$estimate, p_partial = rp$p.value)
}))
cat(sprintf("\n  Holm-adjusted across the 3 independent anatomical ROIs: %s\n",
            paste(sprintf("%s p=%.3f", res$roi[1:3],
                          p.adjust(res$p[1:3], "holm")), collapse = "  ")))

cat("\n=== Sanity: is conn_diff related to motion? ===\n")
ctm <- cor.test(D$conn_diff, D$fd)
cat(sprintf("  r(conn_diff, meanFD) = %+.3f  p = %.4f\n", ctm$estimate, ctm$p.value))

cat("\n=== Interpretation guards ===\n")
cat("* EXPLORATORY and unregistered, run after both H2 and H4 were known. Not a test\n")
cat("  of any registered hypothesis.\n")
cat("* N = 56 gives 80% power for r ~ .37. Anything smaller than that is not\n")
cat("  detectable here, so a null does not establish independence of the two effects.\n")
cat("* The H2-cluster ROI was selected on the group mean of the same cope and is\n")
cat("  reported for completeness only; the anatomical ROIs carry the inference.\n")
cat("* A positive correlation would NOT establish a shared mechanism: both measures\n")
cat("  derive from the same runs, so shared state (arousal, motion, vigilance) can\n")
cat("  couple them without any common neural cause. Motion is partialled above;\n")
cat("  arousal and vigilance are not measured.\n")
sink(); close(con)
fwrite(D, file.path(ROOT, "group", "H4xH2_subject_level.csv"))

## ---- 6. figure ---------------------------------------------------------------
BLUE <- "#2a78d6"; ORNG <- "#eb6834"; SURF <- "#fcfcfb"
INK <- "#0b0b0b"; INK2 <- "#52514e"; MUTED <- "#898781"; GRID <- "#e1e0d9"; AXIS <- "#c3c2b7"
pd <- rbindlist(lapply(names(masks), function(n)
  data.table(roi = lab[n], x = D$conn_diff, y = D[[paste0("diff_", n)]])))
pd[, roi := factor(roi, levels = lab)]
ann <- res[, .(roi = factor(label, levels = lab),
               txt = sprintf("r = %+.3f, p = %.3f", r, p))]
p <- ggplot(pd, aes(x, y)) +
  geom_hline(yintercept = 0, colour = GRID, linewidth = .3) +
  geom_vline(xintercept = 0, colour = GRID, linewidth = .3) +
  geom_smooth(method = "lm", formula = y ~ x, colour = BLUE, fill = BLUE, alpha = .13, linewidth = .8) +
  geom_point(colour = ORNG, size = 2, alpha = .8) +
  geom_point(size = 2, shape = 21, fill = NA, colour = SURF, stroke = .5) +
  geom_text(data = ann, aes(x = -Inf, y = Inf, label = txt), hjust = -0.1, vjust = 1.6,
            size = 3.2, colour = INK, fontface = "bold", inherit.aes = FALSE) +
  facet_wrap(~roi, scales = "free_y", nrow = 1) +
  labs(title = "Does greater prefrontal DMN-ECN coupling accompany greater analytic-vs-decentered differentiation?",
       subtitle = paste0("x: per-participant H4 effect, z(Decentered) - z(Analytic).   y: per-participant H2 effect, [Sui-Neu]Analytic - [Sui-Neu]Decentered.\nPositive on both axes = the group-level direction of each finding. N = ", nrow(D), ", exploratory."),
       x = "connectivity difference (Fisher z)", y = "activation differentiation (Ana - Dec)",
       caption = "Anatomical ROIs are independent of the H2 selection contrast and carry the inference; the H2-cluster ROI is circular and shown for completeness.") +
  theme_minimal(base_size = 11, base_family = "sans") +
  theme(plot.background = element_rect(fill = SURF, colour = NA),
        panel.background = element_rect(fill = SURF, colour = NA),
        panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = GRID, linewidth = .3),
        axis.line = element_line(colour = AXIS, linewidth = .3),
        axis.text = element_text(colour = INK2), axis.title = element_text(colour = INK2),
        strip.text = element_text(colour = INK, face = "bold", size = 9),
        plot.title = element_text(colour = INK, face = "bold", size = 12),
        plot.subtitle = element_text(colour = INK2, size = 9, lineheight = 1.15),
        plot.caption = element_text(colour = MUTED, size = 8, hjust = 0))
ggsave(file.path(ROOT, "figures", "H4xH2.png"), p, width = 14, height = 4.6, dpi = 200, bg = SURF)
cat("\nwrote group/H4xH2_coupling_differentiation.txt, H4xH2_subject_level.csv, figures/H4xH2.png\n")
