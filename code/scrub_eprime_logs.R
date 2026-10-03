#!/usr/bin/env Rscript
# scrub_eprime_logs.R — publishable copies of the raw E-Prime task logs.
#
#   MINDLOCK_EPRIME=<raw log dir> Rscript code/scrub_eprime_logs.R
#
# The raw logs live outside the repository (shared drive: Data/behavior/<NNN>/). This
# copies the runs that repo/Rcode/C1_Read_eprime_data.R imports into
# repo/Data/eprime/<NNN>/, with one change: the session date and clock time are
# replaced by REDACTED. The scan date of a known clinical cohort is an indirect
# identifier; nothing else in the logs is. They hold no demographics and no free text,
# the cue fields are S/N codes, and the E-Prime subject number is the sub-NNN pseudonym
# itself, so no second key is introduced. The 2021-07-21 in every filename is the task
# version, not a session date.
#
# Output is UTF-8 with LF line endings (E-Prime writes UTF-16LE with CRLF), so the logs
# read as text on GitHub and diff cleanly. C1 parses either encoding.
#
# Only the .txt logs are copied. The .edat2 files (binary) and the
# -ExperimentAdvisorReport.xml timing audits both carry the session date, and C1
# reads neither.
#
# Verified 2026-10-02: C1 run on the output reproduces repo/Data/BehavioralProcessed.csv
# byte-identically (221 runs, 13260 rows). code/reproduce_R.sh re-checks this every run.
ROOT <- Sys.getenv("MINDLOCK_ROOT", unset = "/media/normega/BigStore/Mindlock")
SRC  <- Sys.getenv("MINDLOCK_EPRIME")
DEST <- file.path(ROOT, "repo", "Data", "eprime")
if (!nzchar(SRC) || !dir.exists(SRC))
  stop("Set MINDLOCK_EPRIME to the raw E-Prime log directory (Data/behavior/ on the shared drive).")

# The same selection C1 makes, so the published set is exactly the analysed set.
files <- list.files(SRC, pattern = "\\.txt$", full.names = TRUE, recursive = TRUE)
files <- files[grepl("IMAGEN_USBTriggerStartOnly", files) &
               !grepl("test", files) & !grepl("999", files)]
if (!length(files)) stop("No E-Prime logs found under ", SRC)

# Header fields carrying the session date or time. Clock.Information is an XML blob
# with two DateUtc stamps.
DATED <- "^(\\s*(SessionDate|SessionTime|SessionStartDateTimeUtc|Clock\\.Information):).*$"

read_log <- function(f) {
  raw <- readBin(f, "raw", file.info(f)$size)
  enc <- if (length(raw) >= 2 && raw[1] == as.raw(0xff) && raw[2] == as.raw(0xfe)) "UTF-16LE" else "UTF-8"
  if (enc == "UTF-16LE") raw <- raw[-(1:2)]                       # drop the BOM
  txt <- iconv(list(raw), from = enc, to = "UTF-8")
  strsplit(sub("^\ufeff", "", txt), "\r?\n")[[1]]
}

unlink(DEST, recursive = TRUE)        # a run removed upstream must not linger here
n_red <- 0L
for (f in files) {
  x   <- read_log(f)
  hit <- grepl(DATED, x, perl = TRUE)
  x[hit] <- sub(DATED, "\\1 REDACTED", x[hit], perl = TRUE)
  n_red <- n_red + sum(hit)
  out <- file.path(DEST, basename(dirname(f)), basename(f))
  dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
  con <- file(out, "wb"); writeLines(x, con, sep = "\n", useBytes = TRUE); close(con)
}

# Check the result, not the intention: no calendar date may survive except the task
# version in the Experiment name and DataFile.Basename.
left <- unlist(lapply(list.files(DEST, recursive = TRUE, full.names = TRUE), function(f) {
  x <- readLines(f, warn = FALSE)
  x <- x[!grepl("^\\s*(Experiment|DataFile\\.Basename):", x)]
  # '-' and '/' only: E-Prime version strings (2.0.10.252) are dotted.
  grep("\\b[0-9]{1,4}[-/][0-9]{1,2}[-/][0-9]{2,4}\\b", x, value = TRUE)
}))
if (length(left)) stop("Date-like strings survived the scrub:\n", paste(head(unique(left)), collapse = "\n"))

cat(sprintf("Scrubbed %d logs from %d participants into %s (%d header lines redacted)\n",
            length(files), length(unique(basename(dirname(files)))), DEST, n_red))
