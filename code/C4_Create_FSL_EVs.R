# =============================================================================
# C4_Create_FSL_EVs.R
# Generates FSL FEAT 3-column EV files + per-run confound EV files for the
# full-FSL first-level model.
#
# Outputs (to the local imaging drive so WSL/FSL can read them at /mnt/g):
#   G:/Mindlock/FSL/evs/<sub>/<sub>_<run>_<regressor>.txt   (onset dur 1)
#   G:/Mindlock/FSL/confounds/<sub>/<sub>_<run>_confounds.txt (18 cols, no header)
#
# Task regressors per run (each imagery block occurs once per condition/run):
#   Generation   x {Sense,Judge} x {N,S}            (4)  -> variant A of-interest
#   Maintenance  x {Sense,Judge} x {N,S}            (4)  -> variant A reactivity
#   GenMaint     x {Sense,Judge} x {N,S}            (4)  -> variant B (combined)
#   Rating (ImgAffRating, collapsed across conditions)(1) -> nuisance
#   Flanker      x {Sense,Judge} x {Cong,Incong}    (4)  -> exploratory (mode carryover)
#
# Empty conditions get a null "0 0 0" event so FEAT includes an empty regressor
# without erroring.
# =============================================================================

rm(list = ls())
suppressMessages(library(data.table))
options(readr.show_col_types = FALSE)

# ── Settings ─────────────────────────────────────────────────────────────────

# Paths. MINDLOCK_ROOT has the SAME meaning as in code/config.sh: the analysis
# root containing fmriprep/, FSL/, fsl_results/ and the repo/ subtree. On the
# Linux box that single variable is enough:
#   export MINDLOCK_ROOT=/media/normega/BigStore/Mindlock
# On Windows the repository and the imaging drive are different volumes, so
# override the two independently:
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

behave_file  <- file.path(repo_dir, "Data", "BehavioralProcessed.csv")
fmriprep_dir <- file.path(imaging_dir, "fmriprep")
out_root     <- file.path(imaging_dir, "FSL")
ev_root      <- file.path(out_root, "evs")
conf_root    <- file.path(out_root, "confounds")

# Confound set: 6 rigid-body motion parameters + first derivatives (12),
# csf + framewise_displacement (2), 6 aCompCor components = 20.
#
# CORRECTED 2026-07-28: rot_z and rot_z_derivative1 were previously absent, so
# only 5 of the 6 rigid-body parameters were modelled and in-plane rotation was
# left in the residuals. The omission was inherited from the SPM Step-3 list
# this was copied from "for comparability", where the same two terms are
# missing. The completed first-level FEAT runs used the 18-term version; see
# the provenance guard below before regenerating.
confounds <- c(
  "trans_x", "trans_x_derivative1",
  "trans_y", "trans_y_derivative1",
  "trans_z", "trans_z_derivative1",
  "rot_x",   "rot_x_derivative1",
  "rot_y",   "rot_y_derivative1",
  "rot_z",   "rot_z_derivative1",
  "csf",     "framewise_displacement",
  "a_comp_cor_00", "a_comp_cor_01", "a_comp_cor_02",
  "a_comp_cor_03", "a_comp_cor_04", "a_comp_cor_05"
)

frames   <- c("Sense", "Judge")
contents <- c("N", "S")
congr    <- c("Cong", "Incong")

# ── Load ──────────────────────────────────────────────────────────────────────

d <- fread(behave_file)

# ── Provenance guard ──────────────────────────────────────────────────────────
# Every completed first-level .feat was fitted against the confound files
# currently on disk. Rewriting them with a different number of columns would
# leave those results unreproducible from the inputs sitting next to them —
# the design.fsf just points at the confound file and does not record its width.
# So refuse to clobber a differently-sized set unless the rewrite is explicit.
#
# To regenerate deliberately (and then re-run the first levels):
#   MINDLOCK_CONFOUND_REWRITE=1 Rscript C4_Create_FSL_EVs.R

existing_conf <- list.files(conf_root, pattern = "_confounds\\.txt$",
                            recursive = TRUE, full.names = TRUE)

if (length(existing_conf) > 0) {
  n_existing <- length(scan(existing_conf[1], what = "", nlines = 1,
                           quiet = TRUE))
  if (n_existing != length(confounds) &&
      !identical(Sys.getenv("MINDLOCK_CONFOUND_REWRITE"), "1")) {
    stop(sprintf(paste0(
      "Refusing to overwrite %d existing confound files.\n",
      "  on disk:      %d columns (what the existing .feat results were fitted with)\n",
      "  this script:  %d columns\n",
      "Regenerating invalidates every first-level result built from them.\n",
      "If that is intended, re-run with MINDLOCK_CONFOUND_REWRITE=1 and then\n",
      "re-run the first-level FEAT batch and all downstream group analyses."),
      length(existing_conf), n_existing, length(confounds)))
  }
}

# ── Helper: write a 3-column EV (onset duration weight) ───────────────────────
# Empty selection -> single null event so FEAT models an (empty) regressor.

write_ev <- function(dt, path) {
  if (nrow(dt) == 0) {
    fwrite(data.table(0, 0, 0), path, sep = " ", col.names = FALSE)
  } else {
    ev <- dt[order(onset), .(onset, duration, weight = 1)]
    fwrite(ev, path, sep = " ", col.names = FALSE)
  }
}

# ── Main loop over subject × run ──────────────────────────────────────────────

subruns <- unique(d[, .(subid, run)])
cat(sprintf("Generating EVs for %d subject-runs...\n", nrow(subruns)))

warn_count <- 0

for (i in seq_len(nrow(subruns))) {

  sid <- subruns$subid[i]
  rn  <- subruns$run[i]
  dd  <- d[subid == sid & run == rn]
  tag <- paste0(sid, "_", rn)

  ev_dir   <- file.path(ev_root,   sid)
  conf_dir <- file.path(conf_root, sid)
  dir.create(ev_dir,   recursive = TRUE, showWarnings = FALSE)
  dir.create(conf_dir, recursive = TRUE, showWarnings = FALSE)

  # Generation / Maintenance / GenMaint  ×  frame × content
  for (fr in frames) for (co in contents) {
    cc <- paste0(fr, "_", co)
    write_ev(dd[trial_type == "Generation"           & frame == fr & content == co],
             file.path(ev_dir, paste0(tag, "_Gen_",      cc, ".txt")))
    write_ev(dd[trial_type == "Maintainance"          & frame == fr & content == co],
             file.path(ev_dir, paste0(tag, "_Maint_",    cc, ".txt")))
    write_ev(dd[trial_type == "GenerationMaintanance" & frame == fr & content == co],
             file.path(ev_dir, paste0(tag, "_GenMaint_", cc, ".txt")))
  }

  # Rating (collapsed across conditions) — nuisance
  write_ev(dd[trial_type == "ImgAffRating"],
           file.path(ev_dir, paste0(tag, "_Rating.txt")))

  # Flanker × frame × congruency — exploratory (mode carryover)
  for (fr in frames) for (cv in congr) {
    write_ev(dd[trial_type == "FlankerEvent" & frame == fr & cuevalidity == cv],
             file.path(ev_dir, paste0(tag, "_Flk_", fr, "_", cv, ".txt")))
  }

  # ── Confound EV file from fMRIPrep TSV ──────────────────────────────────────
  # fMRIPrep zero-pads run numbers inconsistently across subjects (run-1 vs
  # run-01), so match either form by run number. EVs/confounds are always keyed
  # on the canonical single-digit behavioural label (rn); the FEAT driver
  # normalises BOLD run labels the same way when locating them.
  run_num  <- as.integer(sub("run-", "", rn))
  func_dir <- file.path(fmriprep_dir, sid, "ses-1", "func")
  tsv_hits <- list.files(
    func_dir,
    pattern    = sprintf("task-IMAGEN_run-0*%d_desc-confounds_timeseries\\.tsv$", run_num),
    full.names = TRUE)

  if (length(tsv_hits) == 0) {
    warning(sprintf("%s: no fMRIPrep confound tsv (imaging run missing) — skipping confounds", tag))
    warn_count <- warn_count + 1; next
  }
  tsv <- tsv_hits[1]

  ct   <- fread(tsv)
  miss <- setdiff(confounds, names(ct))
  if (length(miss)) {
    warning(sprintf("%s missing confounds: %s", tag, paste(miss, collapse = ", ")))
    warn_count <- warn_count + 1
  }
  use <- intersect(confounds, names(ct))
  cm  <- ct[, ..use]

  # Coerce to numeric; replace NaN/NA (e.g. t=1 derivatives) with column mean
  for (cn in names(cm)) {
    v <- suppressWarnings(as.numeric(cm[[cn]]))
    v[is.na(v)] <- mean(v, na.rm = TRUE)
    cm[[cn]] <- v
  }

  fwrite(cm, file.path(conf_dir, paste0(tag, "_confounds.txt")),
         sep = " ", col.names = FALSE)
}

cat(sprintf("\nDone. %d subject-runs, %d warnings.\n", nrow(subruns), warn_count))
cat("EVs:       ", ev_root,   "\n")
cat("Confounds: ", conf_root, "\n")
