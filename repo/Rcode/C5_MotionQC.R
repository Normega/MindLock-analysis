# =============================================================================
# C5_MotionQC.R
# Per-participant head-motion summary from fMRIPrep confound TSVs.
#
# Replaces Mindlock_QC_Motion.m, which lived with the archived SPM pipeline.
# Nothing here is SPM- or FSL-specific: framewise displacement, DVARS,
# std_DVARS and RMSD are all computed by fMRIPrep, and this script only reads
# and summarises them. FEAT cannot supply these — the first-level model runs
# with mc=0 because fMRIPrep already did motion correction, so no MCFLIRT
# parameters are produced.
#
# Exclusion thresholds (Power et al., 2012; Parkes et al., 2018):
#   mean FD > 0.5 mm                  -> exclude (primary threshold)
#   > 20% of volumes with FD > 0.5 mm -> exclude
#   mean FD > 0.2 mm                  -> strict threshold, flagged only
#
# Outputs (to <MINDLOCK_ROOT>/Data):
#   motionQC.csv, QC_MeanFD_perSubject.png,
#   QC_PctScrubbed_perSubject.png, QC_FD_Timeseries.png
# =============================================================================

rm(list = ls())
suppressMessages({
  library(data.table)
  library(ggplot2)
})

# ── Settings ─────────────────────────────────────────────────────────────────

# MINDLOCK_ROOT has the SAME meaning as in code/config.sh: the analysis root
# containing fmriprep/, FSL/ and the repo/ subtree. On Linux that is enough:
#   export MINDLOCK_ROOT=/media/normega/BigStore/Mindlock
# On Windows the repo and imaging live on different volumes, so override both:
#   MINDLOCK_REPO="I:/Shared drives/MindLock/repo2/repo"
#   MINDLOCK_IMAGING="G:/Mindlock"
# Treat an empty value as unset — Sys.getenv(unset=) only covers truly-absent
# variables, but `VAR= cmd` and cleared shell vars yield "".
getenv_or <- function(name, default) {
  v <- Sys.getenv(name)
  if (nzchar(v)) v else default
}

mindlock_root <- Sys.getenv("MINDLOCK_ROOT")

repo_dir <- getenv_or("MINDLOCK_REPO", if (nzchar(mindlock_root))
  file.path(mindlock_root, "repo") else "I:/Shared drives/MindLock/repo2/repo")

imaging_dir <- getenv_or("MINDLOCK_IMAGING", if (nzchar(mindlock_root))
  mindlock_root else "G:/Mindlock")

if (!dir.exists(repo_dir))
  stop("Repository root not found: ", repo_dir,
       "\nSet MINDLOCK_REPO, or MINDLOCK_ROOT with a repo/ subdirectory.")
if (!dir.exists(file.path(imaging_dir, "fmriprep")))
  stop("No fmriprep/ under imaging root: ", imaging_dir,
       "\nSet MINDLOCK_IMAGING, or MINDLOCK_ROOT.")

fmriprep_dir <- file.path(imaging_dir, "fmriprep")
data_dir     <- file.path(repo_dir, "Data")

fd_thresh_strict   <- 0.2   # mm, flag only
fd_thresh_standard <- 0.5   # mm, primary exclusion threshold
pct_thresh         <- 20    # % of volumes above the standard threshold

# Task runs only — the resting run is analysed separately (H4/H5).
task_pattern <- "task-IMAGEN.*_desc-confounds_timeseries\\.tsv$"

metrics <- c("framewise_displacement", "dvars", "std_dvars", "rmsd")

# ── Collect per subject ───────────────────────────────────────────────────────

subs <- sort(grep("^sub-", list.dirs(fmriprep_dir, recursive = FALSE,
                                     full.names = FALSE), value = TRUE))
cat(sprintf("Found %d subjects under %s\n", length(subs), fmriprep_dir))

summaries <- list()
fd_series <- list()

for (s in subs) {

  func_dir <- file.path(fmriprep_dir, s, "ses-1", "func")
  tsvs <- sort(list.files(func_dir, pattern = task_pattern, full.names = TRUE))

  if (length(tsvs) == 0) {
    cat(sprintf("  WARNING: no task confound TSV for %s — skipped\n", s))
    next
  }

  acc <- setNames(vector("list", length(metrics)), metrics)

  for (tsv in tsvs) {
    ct <- fread(tsv, na.strings = c("n/a", "NA", ""))
    for (m in metrics) {
      v <- if (m %in% names(ct)) suppressWarnings(as.numeric(ct[[m]])) else NA_real_
      # fMRIPrep leaves t=1 as n/a for derivative-based metrics. Drop rather
      # than impute: this is QC, not a regressor.
      acc[[m]] <- c(acc[[m]], v[!is.na(v)])
    }
  }

  fd <- acc[["framewise_displacement"]]
  if (length(fd) == 0) {
    cat(sprintf("  WARNING: no usable FD for %s — skipped\n", s))
    next
  }

  summaries[[s]] <- data.table(
    subid           = s,
    nRuns           = length(tsvs),
    nVols           = length(fd),
    meanFD          = round(mean(fd), 3),
    maxFD           = round(max(fd), 3),
    pctAbove_0p2mm  = round(100 * mean(fd > fd_thresh_strict), 1),
    pctAbove_0p5mm  = round(100 * mean(fd > fd_thresh_standard), 1),
    meanDVARS       = round(mean(acc[["dvars"]]), 2),
    meanStdDVARS    = round(mean(acc[["std_dvars"]]), 2),
    meanRMSD        = round(mean(acc[["rmsd"]]), 3)
  )

  fd_series[[s]] <- data.table(subid = s, vol = seq_along(fd), fd = fd)

  cat(sprintf("  %s: meanFD=%.3f maxFD=%.3f pct>0.5mm=%.1f%%\n",
              s, mean(fd), max(fd), 100 * mean(fd > fd_thresh_standard)))
}

qc <- rbindlist(summaries)
fdts <- rbindlist(fd_series)

# ── Exclusion flags ───────────────────────────────────────────────────────────

qc[, flag_meanFD  := as.integer(meanFD > fd_thresh_standard)]
qc[, flag_pctVols := as.integer(pctAbove_0p5mm > pct_thresh)]
qc[, flag_exclude := as.integer(flag_meanFD == 1 | flag_pctVols == 1)]

fwrite(qc, file.path(data_dir, "motionQC.csv"))

# ── Console report ────────────────────────────────────────────────────────────

cat("\n========== MOTION QC SUMMARY ==========\n")
cat(sprintf("Participants:         %d\n", nrow(qc)))
cat(sprintf("Mean FD (group):      %.3f mm\n", mean(qc$meanFD)))
cat(sprintf("Flagged (meanFD>%.1f): %d\n", fd_thresh_standard, sum(qc$flag_meanFD)))
cat(sprintf("Flagged (pct>%d%%):    %d\n", pct_thresh, sum(qc$flag_pctVols)))
cat(sprintf("Total to review:      %d\n\n", sum(qc$flag_exclude)))

if (any(qc$flag_exclude == 1)) {
  print(qc[flag_exclude == 1,
           .(subid, meanFD, maxFD, pctAbove_0p5mm, flag_meanFD, flag_pctVols)])
} else {
  cat("No participants flagged.\n")
}

# ── Figures ───────────────────────────────────────────────────────────────────

ord <- qc[order(-meanFD), subid]
qc[, subid_f := factor(subid, levels = ord)]

p_fd <- ggplot(qc, aes(subid_f, meanFD)) +
  geom_col(fill = "#6699e6") +
  geom_hline(yintercept = fd_thresh_standard, colour = "red",
             linetype = "dashed", linewidth = 0.7) +
  geom_hline(yintercept = fd_thresh_strict, colour = "black",
             linetype = "dashed", linewidth = 0.4) +
  labs(x = "Participant", y = "Mean FD (mm)",
       title = "Mean framewise displacement per participant",
       subtitle = sprintf("dashed: %.1f mm exclusion, %.1f mm strict",
                          fd_thresh_standard, fd_thresh_strict)) +
  theme_minimal(base_size = 9) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(data_dir, "QC_MeanFD_perSubject.png"), p_fd,
       width = 10, height = 4, dpi = 150)

p_pct <- ggplot(qc, aes(subid_f, pctAbove_0p5mm)) +
  geom_col(fill = "#e68066") +
  geom_hline(yintercept = pct_thresh, colour = "red",
             linetype = "dashed", linewidth = 0.7) +
  labs(x = "Participant", y = "% volumes with FD > 0.5 mm",
       title = "Percentage of high-motion volumes per participant",
       subtitle = sprintf("dashed: %d%% exclusion threshold", pct_thresh)) +
  theme_minimal(base_size = 9) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(data_dir, "QC_PctScrubbed_perSubject.png"), p_pct,
       width = 10, height = 4, dpi = 150)

p_ts <- ggplot(fdts, aes(vol, fd)) +
  geom_line(colour = "#6699e6", linewidth = 0.3) +
  geom_hline(yintercept = fd_thresh_standard, colour = "red",
             linetype = "dashed", linewidth = 0.3) +
  facet_wrap(~ subid, ncol = 4, scales = "free_y") +
  labs(x = "Volume (runs concatenated)", y = "FD (mm)",
       title = "Framewise displacement timeseries") +
  theme_minimal(base_size = 7)
ggsave(file.path(data_dir, "QC_FD_Timeseries.png"), p_ts,
       width = 14, height = 2 * ceiling(nrow(qc) / 4), dpi = 110, limitsize = FALSE)

cat(sprintf("\nWrote motionQC.csv and 3 QC figures to: %s\n", data_dir))
