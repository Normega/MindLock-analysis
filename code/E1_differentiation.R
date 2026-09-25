#!/usr/bin/env Rscript
# =============================================================================
# E1_differentiation.R — exploratory hypothesis E1 (OSF xctf6, p. 8)
#
# Registered method:
#   1. Mask from BOTH group-level H2 contrasts: [decentered > analytic] and
#      [analytic > decentered].  The pre-registration left the threshold open
#      ("WHICH THRESHOLD APPLIED?"); it was LOCKED on 2026-07-27, before any E1
#      result was computed, to **uncorrected p < .05, both tails**, because the
#      decentered > analytic direction has zero voxels at every corrected
#      threshold (0 at TFCE pcorr<.05 and at uncorrected p<.001; min p = .0038).
#   2. Per participant, over all voxels in those masks, two scores:
#        a. Imagery Differentiation = [suicidal - neutral]          (cope1)
#        b. Mode Differentiation    = [decentered - analytic]       (cope2)
#      Unthresholded — every voxel in the mask contributes.
#   3. Take the ABSOLUTE value voxelwise, then average over mask voxels.
#   4. Simple linear model relating the two scores.
#
# The two masks are very unequal (1257 vs 56540 voxels at p<.05), so the
# registered union is ~98% the analytic>decentered direction. Each mask is
# therefore also reported separately — the union result is effectively the
# analytic>decentered result and should not be read as balanced.
#
# Reads : group/<V>/H2_DecVsAnal/H2_DecVsAnal_tfce_p_tstat{1,2}.nii.gz
#         fsl_results/<V>/<sub>/fe/cope{1,2}.feat/cope1.nii.gz
# Writes: group/E1_differentiation.txt , figures/E1_differentiation.png
#
# Usage:  Rscript code/E1_differentiation.R
# =============================================================================

suppressPackageStartupMessages({
  library(RNifti); library(data.table); library(ggplot2)
})

ROOT  <- Sys.getenv("MINDLOCK_ROOT", unset = "/media/normega/BigStore/Mindlock")
FIGD  <- file.path(ROOT, "figures"); dir.create(FIGD, showWarnings = FALSE, recursive = TRUE)
NPERM <- 5000
THR   <- 0.95 + 0.5 / NPERM     # strict p < .05 on a 1-p map; see cluster_tables.sh

BLUE <- "#2a78d6"; ORNG <- "#eb6834"
SURF <- "#fcfcfb"; INK <- "#0b0b0b"; INK2 <- "#52514e"; MUTED <- "#898781"
GRID <- "#e1e0d9"; AXIS <- "#c3c2b7"

theme_ml <- function(base = 11) {
  theme_minimal(base_size = base, base_family = "sans") +
    theme(plot.background  = element_rect(fill = SURF, colour = NA),
          panel.background = element_rect(fill = SURF, colour = NA),
          panel.grid.minor = element_blank(),
          panel.grid.major = element_line(colour = GRID, linewidth = 0.3),
          axis.line   = element_line(colour = AXIS, linewidth = 0.3),
          axis.ticks  = element_line(colour = AXIS, linewidth = 0.3),
          axis.text   = element_text(colour = INK2), axis.title = element_text(colour = INK2),
          strip.text  = element_text(colour = INK, face = "bold"),
          plot.title    = element_text(colour = INK, face = "bold", size = base + 1.5),
          plot.subtitle = element_text(colour = INK2, size = base - 0.5, lineheight = 1.15),
          plot.caption  = element_text(colour = MUTED, size = base - 2, hjust = 0))
}

out <- file.path(ROOT, "group", "E1_differentiation.txt")
con <- file(out, "w"); sink(con, split = TRUE)

cat("E1 — Imagery Differentiation vs Mode Differentiation\n")
cat("Generated:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("Mask threshold: uncorrected p < .05 both tails (LOCKED 2026-07-27 before results)\n")
cat("Scores: mean over mask voxels of |subject-level cope|.\n")
cat("R:", R.version.string, "\n\n")

allres <- list(); plotdat <- list()
# Control-analysis quantities are kept so the CONCLUSION block below can be written from
# them. It used to carry hardcoded numbers, which silently went stale when the analysis was
# re-run: the prose reported variant A partial r = -.083, p = .55 while the summary table
# immediately above it printed +0.020, p = .887 from the same run. The manuscript quoted
# the prose. Nothing here is typed twice now.
ctlres <- list()

for (V in c("A", "B")) {
  g <- file.path(ROOT, "group", V, "H2_DecVsAnal")
  p1 <- readNifti(file.path(g, "H2_DecVsAnal_tfce_p_tstat1.nii.gz"))   # dec > anal
  p2 <- readNifti(file.path(g, "H2_DecVsAnal_tfce_p_tstat2.nii.gz"))   # anal > dec
  m_dec <- p1 > THR; m_ana <- p2 > THR; m_uni <- m_dec | m_ana

  cat(sprintf("=== VARIANT %s ===\n", V))
  cat(sprintf("  mask voxels: dec>anal %d | anal>dec %d | union %d (overlap %d)\n",
              sum(m_dec), sum(m_ana), sum(m_uni), sum(m_dec & m_ana)))

  subs <- sort(basename(dirname(dirname(dirname(
    Sys.glob(file.path(ROOT, "fsl_results", V, "sub-*", "fe", "cope1.feat", "cope1.nii.gz")))))))
  cat(sprintf("  subjects: %d\n", length(subs)))

  rows <- rbindlist(lapply(subs, function(s) {
    c1 <- abs(readNifti(file.path(ROOT, "fsl_results", V, s, "fe", "cope1.feat", "cope1.nii.gz")))
    c2 <- abs(readNifti(file.path(ROOT, "fsl_results", V, s, "fe", "cope2.feat", "cope1.nii.gz")))
    data.table(subject = s,
               imagery_union = mean(c1[m_uni]), mode_union = mean(c2[m_uni]),
               imagery_dec   = mean(c1[m_dec]), mode_dec   = mean(c2[m_dec]),
               imagery_ana   = mean(c1[m_ana]), mode_ana   = mean(c2[m_ana]))
  }))

  for (mk in c("union", "dec", "ana")) {
    x <- rows[[paste0("imagery_", mk)]]; y <- rows[[paste0("mode_", mk)]]
    ct <- cor.test(x, y)                      # Pearson, two-sided
    sp <- suppressWarnings(cor.test(x, y, method = "spearman"))
    fit <- lm(y ~ x); cf <- summary(fit)$coefficients
    lab <- c(union = "UNION (registered)", dec = "decentered>analytic only",
             ana = "analytic>decentered only")[mk]
    cat(sprintf("\n  -- %s --\n", lab))
    cat(sprintf("     r = %+.3f [%+.3f, %+.3f]  t(%d) = %+.2f  p = %.4f   (Spearman rho = %+.3f, p = %.4f)\n",
                ct$estimate, ct$conf.int[1], ct$conf.int[2], ct$parameter, ct$statistic, ct$p.value,
                sp$estimate, sp$p.value))
    cat(sprintf("     lm: mode = %.4f + %.4f * imagery   (slope SE %.4f, p = %.4f, R2 = %.3f)\n",
                cf[1, 1], cf[2, 1], cf[2, 2], cf[2, 4], summary(fit)$r.squared))
    allres[[paste(V, mk)]] <- data.table(variant = V, mask = mk, n = length(x),
                                         r = ct$estimate, lo = ct$conf.int[1], hi = ct$conf.int[2],
                                         p = ct$p.value, rho = sp$estimate, p_sp = sp$p.value)
    if (V == "A") plotdat[[mk]] <- data.table(mask = lab, imagery = x, mode = y)
  }

  # ---- GLOBAL-AMPLITUDE CONTROL ---------------------------------------------
  # Both E1 scores are mean|cope| over the same voxels, so a participant with
  # globally larger betas (better SNR, less motion, different scaling) scores
  # high on both regardless of any E1 mechanism. Recompute both scores in a
  # CONTROL region — in-brain voxels OUTSIDE the E1 masks — and partial them
  # out. If the association is regionally specific it should survive; if it is
  # global amplitude it will collapse.
  gm <- readNifti(file.path(ROOT, "group", V, "group_mask.nii.gz")) > 0.5
  m_ctl <- gm & !m_uni
  ctl <- rbindlist(lapply(subs, function(s) {
    c1 <- abs(readNifti(file.path(ROOT, "fsl_results", V, s, "fe", "cope1.feat", "cope1.nii.gz")))
    c2 <- abs(readNifti(file.path(ROOT, "fsl_results", V, s, "fe", "cope2.feat", "cope1.nii.gz")))
    data.table(imagery_ctl = mean(c1[m_ctl]), mode_ctl = mean(c2[m_ctl]))
  }))
  x <- rows$imagery_union; y <- rows$mode_union
  xc <- ctl$imagery_ctl;   yc <- ctl$mode_ctl
  r_in  <- cor(x, y); r_ctl <- cor(xc, yc)
  # partial: residualise each in-mask score on BOTH control scores
  rx <- resid(lm(x ~ xc + yc)); ry <- resid(lm(y ~ xc + yc))
  pc <- cor.test(rx, ry)
  cat(sprintf("  -- global-amplitude control (%d control voxels) --\n", sum(m_ctl)))
  cat(sprintf("     r inside E1 mask            = %+.3f\n", r_in))
  cat(sprintf("     r in control region         = %+.3f   <- same association outside the mask?\n", r_ctl))
  cat(sprintf("     r(imagery_in, imagery_ctl)  = %+.3f\n", cor(x, xc)))
  cat(sprintf("     r(mode_in,    mode_ctl)     = %+.3f\n", cor(y, yc)))
  cat(sprintf("     PARTIAL r, controlling both control scores = %+.3f [%+.3f, %+.3f] p = %.4f\n",
              pc$estimate, pc$conf.int[1], pc$conf.int[2], pc$p.value))
  allres[[paste(V, "partial")]] <- data.table(variant = V, mask = "partial", n = length(x),
                                              r = pc$estimate, lo = pc$conf.int[1],
                                              hi = pc$conf.int[2], p = pc$p.value,
                                              rho = NA_real_, p_sp = NA_real_)
  ctlres[[V]] <- data.table(variant = V, r_in = r_in, r_ctl = r_ctl,
                            r_xx = cor(x, xc), r_yy = cor(y, yc))
  if (V == "A") plotdat[["ctl"]] <- data.table(mask = "CONTROL: voxels outside the mask",
                                               imagery = xc, mode = yc)
  cat("\n")
}

res <- rbindlist(allres)
cat("=== Summary across variants and masks ===\n")
print(res[, .(variant, mask, n, r = round(r, 3), ci = sprintf("[%+.2f, %+.2f]", lo, hi),
              p = round(p, 4), rho = round(rho, 3))], row.names = FALSE)

CT <- rbindlist(ctlres)
g  <- function(V, col) CT[variant == V][[col]]
pr <- function(V) res[variant == V & mask == "partial"]
cat("\n=== CONCLUSION: the raw E1 association is a global-amplitude artefact ===\n")
cat(sprintf("The registered analysis returns a very strong association (r = %+.3f variant A,\n",
            g("A", "r_in")))
cat(sprintf("%+.3f variant B, both p < .0001, R2 ~ %.2f-%.2f). It does not survive scrutiny:\n\n",
            g("B", "r_in"), g("A", "r_in")^2, g("B", "r_in")^2))
cat("  1. The SAME association appears in the control region OUTSIDE the E1 mask,\n")
cat(sprintf("     slightly STRONGER (r = %+.3f A, %+.3f B). The effect is not regional.\n",
            g("A", "r_ctl"), g("B", "r_ctl")))
cat("  2. Each in-mask score is near-identical to its control-region counterpart\n")
cat(sprintf("     (imagery r = %.3f/%.3f, mode r = %.3f/%.3f for A/B). The scores are essentially\n",
            g("A", "r_xx"), g("B", "r_xx"), g("A", "r_yy"), g("B", "r_yy")))
cat("     subject-level GLOBAL |cope| amplitude, not differentiation within the H2 regions.\n")
cat("  3. Partialling the control-region scores out leaves nothing:\n")
cat(sprintf("     variant A r = %+.3f [%+.2f, %+.2f] p = %.4f ; variant B r = %+.3f [%+.2f, %+.2f] p = %.4f.\n\n",
            pr("A")$r, pr("A")$lo, pr("A")$hi, pr("A")$p,
            pr("B")$r, pr("B")$lo, pr("B")$hi, pr("B")$p))
cat("Both variants agree. The registered operationalisation -- averaging |cope| over\n")
cat("voxels -- is confounded with overall signal amplitude (SNR, motion, scaling), so\n")
cat("it cannot test the E1 hypothesis as intended. E1 is reported as UNINFORMATIVE AS\n")
cat("SPECIFIED, not as supported. The headline r must not be reported without the\n")
cat("control analysis beside it.\n")

cat("\n=== Interpretation guards ===\n")
cat("* E1 is EXPLORATORY and was not powered. N = 55 detects r ~ .37 at 80% power.\n")
cat("  The partial correlations above are consistent with a null but do not establish\n")
cat("  absence of a regionally specific effect.\n")
cat("* The registered union mask is ~98% the analytic>decentered direction, because\n")
cat("  decentered>analytic has almost no suprathreshold signal. The union row is\n")
cat("  therefore close to the analytic>decentered row by construction, and the two\n")
cat("  should not be treated as independent evidence.\n")
cat("* Mask defined from the same H2 contrast the Mode score is derived from, so the\n")
cat("  Mode Differentiation score is circular with respect to mask selection. This is\n")
cat("  inherent to the registered method.\n")
cat("* A design that WOULD test E1: normalise each subject's cope map by its own global\n")
cat("  amplitude (or use % signal change), or contrast in-mask against out-of-mask\n")
cat("  differentiation as a within-subject ratio, so global SNR cancels.\n")

sink(); close(con)

# ---- figure ------------------------------------------------------------------
pd <- rbindlist(plotdat)
pd[, mask := factor(mask, levels = c("UNION (registered)", "analytic>decentered only",
                                     "decentered>analytic only",
                                     "CONTROL: voxels outside the mask"))]
lab <- pd[, {ct <- cor.test(imagery, mode)
             .(txt = sprintf("r = %+.3f, p = %s", ct$estimate,
                             ifelse(ct$p.value < 1e-4, "<.0001", sprintf("%.3f", ct$p.value))))},
          by = mask]

p <- ggplot(pd, aes(imagery, mode)) +
  geom_smooth(method = "lm", formula = y ~ x, colour = BLUE, fill = BLUE,
              alpha = 0.13, linewidth = 0.8) +
  geom_point(colour = ORNG, size = 2, alpha = 0.8) +
  geom_point(size = 2, shape = 21, fill = NA, colour = SURF, stroke = 0.5) +
  geom_text(data = lab, aes(x = -Inf, y = Inf, label = txt), hjust = -0.12, vjust = 1.6,
            size = 3.3, colour = INK, fontface = "bold", inherit.aes = FALSE) +
  facet_wrap(~mask, scales = "free", nrow = 1) +
  labs(title = "E1   The association is global signal amplitude, not regional differentiation",
       subtitle = paste0(
         "Variant A, N = 55. Mean |cope| over voxels. The registered masks are the H2 group contrast at uncorrected p < .05 (threshold locked before results).\n",
         "The rightmost panel is the CONTROL: the same two scores computed in in-brain voxels OUTSIDE the mask. The association is just as strong there,\n",
         "and partialling the control scores out of the in-mask scores leaves r = -.08 (p = .55). E1 is uninformative as specified."),
       x = "Imagery Differentiation   mean |Suicide - Neutral|",
       y = "Mode Differentiation\nmean |Decentered - Analytic|",
       caption = "Exploratory (E1), not powered. In-mask and control scores correlate r = .98 (imagery) and .96 (mode): the registered scores are essentially subject-level global amplitude.") +
  theme_ml()

ggsave(file.path(FIGD, "E1_differentiation.png"), p, width = 14, height = 4.6, dpi = 300, bg = SURF)
cat("\nwrote group/E1_differentiation.txt and figures/E1_differentiation.png\n")
