# corrp_threshold.R — the whole-brain threshold on randomise corrp (1 - p) maps, for R.
#
#   source(file.path(ROOT, "code", "corrp_threshold.R")); THR <- corrp_thr()
#
# The per-tail alpha is defined once, in code/config.sh (PFWE_TAIL). It is read from the
# environment when a driver has sourced config.sh, otherwise from the file itself, so a
# script run on its own uses the same value. Half a permutation step above 1 - alpha, for
# the reason given in config.sh.
corrp_thr <- function(nperm = 5000, p = NULL) {
  if (is.null(p)) {
    p <- Sys.getenv("PFWE_TAIL")
    if (!nzchar(p)) {
      root <- Sys.getenv("MINDLOCK_ROOT", unset = "/media/normega/BigStore/Mindlock")
      cfg  <- readLines(file.path(root, "code", "config.sh"))
      p    <- sub('^PFWE_TAIL="\\$\\{PFWE_TAIL:-([0-9.]+)\\}".*$', "\\1",
                  grep("^PFWE_TAIL=", cfg, value = TRUE)[1])
    }
  }
  1 - as.numeric(p) + 0.5 / nperm
}
