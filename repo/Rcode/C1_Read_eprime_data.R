# =============================================================================
# C1_Read_eprime_data.R
# Parses MindLock e-prime behavior files and writes BehavioralProcessed.csv
#
# KEY FIX: Flanker rows now receive frame/content labels (forward-fill by
# sorted onset within subject/run) before saving, so downstream MATLAB
# scripts can filter FlankerEvent rows by frame x content without a
# timing-based block-assignment heuristic.
# =============================================================================

rm(list = ls())

# ── Settings ─────────────────────────────────────────────────────────────────

# Repository root. MINDLOCK_ROOT has the SAME meaning as in code/config.sh:
# the analysis root containing fmriprep/, FSL/ and the repo/ subtree, so the
# repository is $MINDLOCK_ROOT/repo. On Linux one variable suffices:
#   export MINDLOCK_ROOT=/media/normega/BigStore/Mindlock
# On Windows, where the repo is on a different volume, set MINDLOCK_REPO:
#   MINDLOCK_REPO="I:/Shared drives/MindLock/repo2/repo"
# Treat an empty value as unset — Sys.getenv(unset=) only covers truly-absent
# variables, but `VAR= cmd` and cleared shell vars yield "".
getenv_or <- function(name, default) {
  v <- Sys.getenv(name)
  if (nzchar(v)) v else default
}

mindlock_root <- Sys.getenv("MINDLOCK_ROOT")

main_dir <- getenv_or("MINDLOCK_REPO", if (nzchar(mindlock_root))
  file.path(mindlock_root, "repo") else "I:/Shared drives/MindLock/repo2/repo")

if (!dir.exists(main_dir)) {
  stop("Repository root not found: ", main_dir,
       "\nSet MINDLOCK_REPO, or MINDLOCK_ROOT with a repo/ subdirectory.")
}

# Defaults to repo/Data/eprime: the versioned copies of the raw logs, with session
# dates and times redacted by code/scrub_eprime_logs.R. Nothing this script reads is
# redacted, and it reproduces BehavioralProcessed.csv byte-identically from them.
# The unredacted originals are on the shared drive (Data/behavior/); point
# MINDLOCK_EPRIME there to read them instead.
path_to_eprime_data <- getenv_or(
  "MINDLOCK_EPRIME",
  file.path(main_dir, "Data", "eprime")
)

if (!dir.exists(path_to_eprime_data)) {
  stop("E-prime source directory not found: ", path_to_eprime_data,
       "\nSet MINDLOCK_EPRIME to the raw behavioural log directory.")
}

output_file <- file.path(main_dir, "Data", "BehavioralProcessed.csv")

# ── Packages ──────────────────────────────────────────────────────────────────

packages <- c("rprime", "tidyverse", "wrapr")
new_packages <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
if (length(new_packages)) install.packages(new_packages)
options(readr.show_col_types = FALSE)
for (thispack in packages) {
  library(thispack, character.only = TRUE, quietly = TRUE, verbose = FALSE)
}

# ── Helper functions ──────────────────────────────────────────────────────────

# Extract numeric time values from e-prime log strings
parse_time <- function(x) as.numeric(gsub("\\D", "", x))

# Extract text labels from e-prime log strings ("Key: Value" → "Value")
parse_text <- function(x) sub(".*: ", "", x)

# Build a tidy event data frame for one trial type
make_events <- function(subid, run, onset, duration, trial_type,
                        frame = NA, content = NA,
                        imgrating = NA, afrating = NA,
                        cuevalidity = NA, RT = NA, ACC = NA) {
  n <- length(onset)
  tibble(
    subid      = rep(subid,      n),
    session    = rep("ses-1",    n),
    run        = rep(run,        n),
    onset      = as.numeric(onset),
    duration   = as.numeric(duration),
    trial_type = rep(trial_type, n),
    frame      = rep_len(as.character(frame),      n),
    content    = rep_len(as.character(content),    n),
    imgrating  = rep_len(as.numeric(imgrating),    n),
    afrating   = rep_len(as.numeric(afrating),     n),
    cuevalidity= rep_len(as.character(cuevalidity),n),
    RT         = rep_len(as.numeric(RT),           n),
    ACC        = rep_len(as.numeric(ACC),          n)
  )
}

# Extract subject ID and run number from a file path.
# Filename convention: ...<sub>_<run>.txt  or  ...-<sub>-<run>.txt
parse_sub_run <- function(filepath) {
  parts   <- str_split(filepath, "/")[[1]]
  subject <- parts[length(parts) - 1]           # parent folder = subject ID
  
  fname   <- parts[length(parts)]
  tokens  <- strsplit(gsub(".txt$", "", fname), "-")[[1]]
  grot1   <- tokens[length(tokens) - 1]
  grot2   <- tokens[length(tokens)]
  
  # Identify which token is the run number (1-4)
  run <- if (nchar(grot1) > nchar(grot2)) {
    grot2
  } else if (nchar(grot2) > nchar(grot1)) {
    grot1
  } else {
    if (!is.na(match(as.numeric(grot1), 1:4))) grot1
    else if (!is.na(match(as.numeric(grot2), 1:4))) grot2
    else stop(paste("Cannot parse run number from:", filepath))
  }
  
  list(subject = subject, run = as.numeric(run))
}


# ── Discover files ────────────────────────────────────────────────────────────

all_files <- list.files(path_to_eprime_data,
                        pattern    = "*.txt",
                        full.names = TRUE,
                        recursive  = TRUE)

import_files <- all_files[
  grepl("IMAGEN_USBTriggerStartOnly", all_files) &
    !grepl("test", all_files) &
    !grepl("999",  all_files)
]

cat(sprintf("Found %d e-prime files.\n", length(import_files)))

# ── Main loop ─────────────────────────────────────────────────────────────────

event_list <- vector("list", length(import_files))

for (fileN in seq_along(import_files)) {
  
  filepath <- import_files[fileN]
  grotdata <- read_eprime(filepath)
  
  # ── Subject / run ───────────────────────────────────────────────────────────
  
  sr      <- tryCatch(parse_sub_run(filepath),
                      error = function(e) { message("Skipping: ", filepath); NULL })
  if (is.null(sr)) next
  
  Subject <- sr$subject
  Run     <- sr$run
  
  # Manual exception: file 04902-1.txt is actually run 2
  if (grepl("04902-1.txt", filepath)) Run <- 2
  
  sub_label <- paste0("sub-", Subject)
  run_label <- paste0("run-", Run)
  cat(sprintf("  %s_%s: %s\n", sub_label, run_label, basename(filepath)))
  
  # ── Experiment start time ───────────────────────────────────────────────────
  
  start_pos    <- grep("StartExp", grotdata)
  StartExpTime <- parse_time(grotdata[start_pos[2]])   # offset = USB "s" sync
  
  # ── Generation ─────────────────────────────────────────────────────────────
  
  gen_onset_pos    <- grep("GenerationStart.OnsetTime",  grotdata)
  gen_offset_pos   <- grep("GenerationStart.OffsetTime", grotdata)
  frame_pos        <- grep("Frame:",  grotdata)
  content_pos      <- grep("Symb1",   grotdata)
  
  gen_onset_raw    <- parse_time(grotdata[gen_onset_pos])
  gen_offset_raw   <- parse_time(grotdata[gen_offset_pos])
  Gen_frame        <- parse_text(grotdata[frame_pos])
  Gen_content      <- parse_text(grotdata[content_pos])
  
  # Translate Norwegian frame labels to English immediately at parse time
  Gen_frame[Gen_frame == "Vurderende"]  <- "Judge"
  Gen_frame[Gen_frame == "Fornemmende"] <- "Sense"
  
  Gen_onset    <- (gen_onset_raw  - StartExpTime) / 1000
  Gen_duration <- (gen_offset_raw - gen_onset_raw) / 1000
  
  # ── Maintenance ─────────────────────────────────────────────────────────────
  
  maint_onset_pos <- grep("GenerationCont.OnsetTime", grotdata)
  maint_onset_raw <- parse_time(grotdata[maint_onset_pos])
  
  Maint_onset    <- (maint_onset_raw - StartExpTime) / 1000
  Maint_duration <- 60 - Gen_duration
  
  # ── Vividness rating ────────────────────────────────────────────────────────
  
  for_onset_pos  <- grep("ForOnset.OnsetTime",  grotdata)
  for_offset_pos <- grep("ForOffset.OnsetTime", grotdata)
  for_resp_pos   <- grep("Forestilling_Resp",   grotdata)
  
  for_onset_raw  <- parse_time(grotdata[for_onset_pos])
  for_offset_raw <- parse_time(grotdata[for_offset_pos])
  img_response   <- as.numeric(parse_text(grotdata[for_resp_pos]))
  
  ImgR_onset    <- (for_onset_raw  - StartExpTime) / 1000
  ImgR_duration <- (for_offset_raw - for_onset_raw) / 1000
  
  # ── Affect rating ───────────────────────────────────────────────────────────
  
  aff_onset_pos  <- grep("AffOnset.OnsetTime",  grotdata)
  aff_offset_pos <- grep("AffOffset.OnsetTime", grotdata)
  aff_resp_pos   <- grep("Affekt_Resp",         grotdata)
  
  aff_onset_raw  <- parse_time(grotdata[aff_onset_pos])
  aff_offset_raw <- parse_time(grotdata[aff_offset_pos])
  aff_response   <- as.numeric(parse_text(grotdata[aff_resp_pos]))
  
  AffR_onset    <- (aff_onset_raw  - StartExpTime) / 1000
  AffR_duration <- (aff_offset_raw - aff_onset_raw) / 1000
  
  # ── Flanker ─────────────────────────────────────────────────────────────────
  
  trial_onset_pos  <- grep("TrialOnset.OnsetTime",  grotdata)
  trial_offset_pos <- grep("TrialOffset.OnsetTime", grotdata)
  rt_pos           <- grep("TrialDisp.RT",          grotdata)
  acc_pos          <- grep("TrialDisp.ACC",         grotdata)
  resp_pos         <- grep("TrialDisp.RESP",        grotdata)
  cond_pos         <- grep("Cond",                  grotdata)
  
  trial_onset_raw  <- parse_time(grotdata[trial_onset_pos])
  trial_offset_raw <- parse_time(grotdata[trial_offset_pos])
  flanker_rt       <- as.numeric(parse_text(grotdata[rt_pos]))
  flanker_acc      <- as.numeric(parse_text(grotdata[acc_pos]))
  flanker_resp     <- parse_text(grotdata[resp_pos])
  flanker_cond     <- parse_text(grotdata[cond_pos])
  
  # No response → NA (not NaN string)
  flanker_rt[flanker_resp  == ""] <- NA
  flanker_acc[flanker_resp == ""] <- NA
  
  Flanker_onset         <- (trial_onset_raw  - StartExpTime) / 1000
  Flanker_duration_trial <- (trial_offset_raw - trial_onset_raw) / 1000
  Flanker_duration_event <- rep(1, length(Flanker_onset))
  
  # Note: frame/content for flanker rows are left NA here and filled below
  # after all trial types are combined and sorted by onset.
  
  # ── Assemble this file's events ─────────────────────────────────────────────
  
  file_events <- bind_rows(
    make_events(sub_label, run_label, Gen_onset, Gen_duration,
                "Generation", Gen_frame, Gen_content),
    
    make_events(sub_label, run_label, Maint_onset, Maint_duration,
                "Maintainance", Gen_frame, Gen_content),
    
    make_events(sub_label, run_label,
                Gen_onset, Gen_duration + Maint_duration,
                "GenerationMaintanance", Gen_frame, Gen_content),
    
    make_events(sub_label, run_label, ImgR_onset, ImgR_duration,
                "ImgRating", Gen_frame, Gen_content,
                imgrating = img_response),
    
    make_events(sub_label, run_label, AffR_onset, AffR_duration,
                "AffRating", Gen_frame, Gen_content,
                afrating = aff_response),
    
    make_events(sub_label, run_label, ImgR_onset,
                ImgR_duration + AffR_duration,
                "ImgAffRating", Gen_frame, Gen_content,
                imgrating = img_response, afrating = aff_response),
    
    make_events(sub_label, run_label, Gen_onset,
                (aff_onset_raw - gen_onset_raw) / 1000,
                "FullBlock", Gen_frame, Gen_content,
                imgrating = img_response, afrating = aff_response),
    
    make_events(sub_label, run_label, Flanker_onset, Flanker_duration_trial,
                "FlankerTrial",
                cuevalidity = flanker_cond,
                RT = flanker_rt, ACC = flanker_acc),
    
    make_events(sub_label, run_label, Flanker_onset, Flanker_duration_event,
                "FlankerEvent",
                cuevalidity = flanker_cond,
                RT = flanker_rt, ACC = flanker_acc)
  )
  
  event_list[[fileN]] <- file_events
}

# ── Combine all files ─────────────────────────────────────────────────────────

events <- dplyr::bind_rows(event_list)

# ── Assign frame / content to flanker rows ────────────────────────────────────
#
# Flanker trials occur in the inter-block interval immediately following each
# imagery block. After sorting by onset within subject/run, a forward fill
# propagates the preceding block's frame and content labels to the flanker rows.
# This is the same approach used in C2 for analysis, now applied at source so
# the saved CSV carries complete labels.
#
# The fill is GROUPED by subid/run. Without grouping it runs across the whole
# frame, so a run whose first event lacked a label would inherit it from the
# PREVIOUS participant. That does not currently happen — every one of the 221
# runs begins with a Generation event, which is always labelled — but the
# guard costs nothing and removes a silent cross-subject leak if the event
# order ever changes.

events <- events %>%
  dplyr::arrange(subid, run, onset) %>%
  dplyr::group_by(subid, run) %>%
  tidyr::fill(frame, content, .direction = "down") %>%
  dplyr::ungroup()

# ── Save ──────────────────────────────────────────────────────────────────────

dir.create(dirname(output_file), showWarnings = FALSE, recursive = TRUE)
write_csv(events, file = output_file)
cat(sprintf("\nSaved %d rows to:\n  %s\n", nrow(events), output_file))

# Quick sanity check: flanker rows should now all have frame/content
flanker_check <- events %>%
  dplyr::filter(trial_type %in% c("FlankerEvent", "FlankerTrial")) %>%
  dplyr::summarise(
    n_total   = dplyr::n(),
    n_missing = sum(is.na(frame) | is.na(content))
  )
cat(sprintf("Flanker rows: %d total, %d with missing frame/content (should be 0)\n",
            flanker_check$n_total, flanker_check$n_missing))