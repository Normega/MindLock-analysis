# =============================================================================
# analysis_sample.R — the imaging analysis sample, resolvable without the
# controlled-access design files.
#
#   source(file.path(ROOT, "code", "analysis_sample.R"))
#   img <- analysis_sample(ROOT)
#
# WHY THIS EXISTS. The behavioural scripts restrict to the imaging sample so the
# two can be compared like for like, and they read that sample from
# group/A/H1_SuiVsNeu/design.keep. That file is a per-subject ID list which sits
# beside a design.mat carrying clinical covariates in the same row order, so it
# is controlled-access and is NOT part of the public repository. Without a
# fallback the behavioural analyses — the ones a stranger can actually reproduce
# — would not run there.
#
# The fallback is repo/Data/motionQC.csv, which is public. Its subid column is
# byte-identical to H1_SuiVsNeu/design.keep (55 IDs on 2026-08-18; 56 IDs,
# same order, re-verified 2026-09-25 after sub-093 was re-included): the
# imaging sample IS the set of participants who passed motion QC, so nothing is
# disclosed by deriving one from the other.
#
# It fails loudly when neither source is present. The previous inline form was
#   img <- if (file.exists(KEEP)) readLines(KEEP) else character(0)
# which degrades to an EMPTY sample — every downstream intersection silently
# yields nothing and the script still writes an output. A missing input should
# stop the run, not quietly change the answer.
# =============================================================================

analysis_sample <- function(ROOT = Sys.getenv("MINDLOCK_ROOT",
                                              unset = "/media/normega/BigStore/Mindlock")) {
  keep <- file.path(ROOT, "group", "A", "H1_SuiVsNeu", "design.keep")
  if (file.exists(keep)) return(readLines(keep))

  qc <- file.path(ROOT, "repo", "Data", "motionQC.csv")
  if (file.exists(qc)) {
    ids <- read.csv(qc, stringsAsFactors = FALSE)$subid
    if (is.null(ids)) stop("motionQC.csv has no 'subid' column: ", qc)
    # Already in "sub-001" form; do NOT coerce to integer, which silently yields
    # an empty intersection against the behavioural CSV.
    return(as.character(ids))
  }

  stop("cannot determine the analysis sample: neither\n  ", keep, "\nnor\n  ", qc,
       "\nexists. The first is controlled-access; the second ships with the public",
       " repository.", call. = FALSE)
}
