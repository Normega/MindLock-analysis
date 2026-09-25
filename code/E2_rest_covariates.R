#!/usr/bin/env Rscript
# =============================================================================
# E2_rest_covariates.R — resting-state connectivity covariates for E2
#
# Registered method (OSF xctf6, p. 8):
#   "Using the resting state fMRI run, we will estimate the mean connectivity
#    between the networks described above using individual voxel correlation
#    scores as described in H4 and H5, for each participant computing one
#    average correlation between the SLN and both SMN and VIS, and one average
#    correlation between DMN and both SMN and VIS. The SLN and DMN connectivity
#    scores will be entered separately as covariates of interest into a
#    second-level (group) analysis of the Decentered Reactivity - Analytic
#    Reactivity interaction."
#
# So per participant, from the whole resting run (no block segmentation):
#   E2_SAL = mean( z(r[SAL,SMN]), z(r[SAL,VIS]) )
#   E2_DMN = mean( z(r[DMN,SMN]), z(r[DMN,VIS]) )
# Fisher-z before averaging, matching H4/H5.
#
# Reads : group/connectivity/network_ts_rest/bp0.01-0.1/<sub>_run-1.tsv
# Writes: group/connectivity/E2_rest_covariates.csv   (subid, E2_SAL, E2_DMN)
#         group/connectivity/E2_rest_covariates.txt   (report)
#
# Usage:  Rscript code/E2_rest_covariates.R
# =============================================================================

suppressPackageStartupMessages({ library(data.table) })

ROOT <- Sys.getenv("MINDLOCK_ROOT", unset = "/media/normega/BigStore/Mindlock")
CONN <- file.path(ROOT, "group", "connectivity")
TSD  <- file.path(CONN, "network_ts_rest", "bp0.01-0.1")

fz <- function(r) atanh(pmin(pmax(r, -0.999999), 0.999999))

files <- sort(Sys.glob(file.path(TSD, "*_run-1.tsv")))
stopifnot(length(files) > 0)

rows <- rbindlist(lapply(files, function(f) {
  sub <- sub("_run-1\\.tsv$", "", basename(f))
  M <- fread(f)
  # registered signal is the MEDIAN network time course (as in H4/H5)
  g <- function(n) M[[paste0(n, "_med")]]
  r_sal_smn <- cor(g("SAL"), g("SMN")); r_sal_vis <- cor(g("SAL"), g("VIS"))
  r_dmn_smn <- cor(g("DMN"), g("SMN")); r_dmn_vis <- cor(g("DMN"), g("VIS"))
  data.table(subject = sub,
             subid   = as.integer(sub("sub-0*", "", sub)),
             n_tr    = nrow(M),
             E2_SAL  = mean(c(fz(r_sal_smn), fz(r_sal_vis))),
             E2_DMN  = mean(c(fz(r_dmn_smn), fz(r_dmn_vis))),
             r_sal_smn = r_sal_smn, r_sal_vis = r_sal_vis,
             r_dmn_smn = r_dmn_smn, r_dmn_vis = r_dmn_vis)
}))
setorder(rows, subid)

fwrite(rows[, .(subid, E2_SAL, E2_DMN)], file.path(CONN, "E2_rest_covariates.csv"))

out <- file.path(CONN, "E2_rest_covariates.txt")
con <- file(out, "w"); sink(con, split = TRUE)
cat("E2 — resting-state connectivity covariates\n")
cat("Generated:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("Source:", TSD, "\n")
cat(sprintf("N = %d participants with usable resting-state data\n", nrow(rows)))
cat(sprintf("Resting run length: %d volumes @ TR 0.8s = %.1f min\n\n",
            rows$n_tr[1], rows$n_tr[1] * 0.8 / 60))
# Exclusions are DERIVED, not asserted: any subject with a resting BOLD in the
# fMRIPrep tree but no extracted time series did not survive denoising. The list
# was hardcoded until 2026-07-31, when four corrupt preproc_bold files and one
# corrupt confounds tsv were replaced from the source export and the sample went
# from 49 to 54 — a hardcoded list would still have claimed N = 49.
rest_bolds <- Sys.glob(file.path(ROOT, "fmriprep", "*", "ses-*", "func",
                       "*task-rest*space-MNI152NLin2009cAsym_desc-preproc_bold.nii.gz"))
all_rest <- sort(unique(sub("_.*$", "", basename(rest_bolds))))
excl <- setdiff(all_rest, rows$subject)
cat(sprintf("Resting BOLD present for %d subjects; usable after denoising: %d\n",
            length(all_rest), nrow(rows)))
if (length(excl)) {
  cat(sprintf("Excluded (no usable rest, %d): %s\n\n", length(excl),
              paste(excl, collapse = ", ")))
} else {
  cat("Excluded: none — every subject with a resting run yielded usable data.\n\n")
}
cat("Descriptives (Fisher-z):\n")
for (v in c("E2_SAL", "E2_DMN")) {
  x <- rows[[v]]
  cat(sprintf("  %-7s mean %+.3f  sd %.3f  range [%+.3f, %+.3f]\n",
              v, mean(x), sd(x), min(x), max(x)))
}
cat(sprintf("\n  correlation between the two covariates: r = %+.3f\n",
            cor(rows$E2_SAL, rows$E2_DMN)))
cat("\nComponent correlations (mean Fisher-z):\n")
for (v in c("r_sal_smn", "r_sal_vis", "r_dmn_smn", "r_dmn_vis")) {
  cat(sprintf("  %-10s %+.3f\n", v, mean(fz(rows[[v]]))))
}
sink(); close(con)

cat("\nwrote E2_rest_covariates.{csv,txt}\n")
