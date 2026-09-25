#!/usr/bin/env Rscript
# =============================================================================
# make_h4conn_covariate.R — per-subject H4 connectivity covariate for X_H4conn_on_H2
#
# EXPLORATORY AND UNREGISTERED. Asks whether the subject-level H4 effect
# (prefrontal DMN-ECN coupling, Decentered minus Analytic) moderates the H2
# whole-brain interaction map.
#
# Definition — identical to the CONFIRMATORY H4 specification, expressed as a
# per-subject difference rather than a group model:
#     pair    DMN_pfc:ECN_pfc
#     window  maint      (Maintenance = primary, as for Variant A in H1-H3)
#     signal  med        (median across voxels = registered; mean = sensitivity)
#     content all        (collapsed, as in the confirmatory H4 test)
#     value   Fisher-z, Decentered - Analytic
#
# PROVENANCE. group/H4conn_covariate.csv was originally produced by hand and no
# script existed; the randomise call was typed at a shell (see FSL/logs/x_h4conn.log).
# On 2026-07-31 the definition was recovered by testing candidate definitions against
# the surviving file: this one reproduced all 55 values to 1.1e-16, the next-best
# candidate being off by 0.118. This script encodes that definition so the covariate
# is reproducible from connectivity_long.csv.
#
# Reads : group/connectivity/connectivity_long.csv   (build_connectivity.py)
# Writes: group/H4conn_covariate.csv                 (subid, H4CONN)
#
# Usage:  Rscript code/make_h4conn_covariate.R
# =============================================================================

suppressPackageStartupMessages({ library(data.table) })

ROOT <- Sys.getenv("MINDLOCK_ROOT", unset = "/media/normega/BigStore/Mindlock")
IN   <- file.path(ROOT, "group", "connectivity", "connectivity_long.csv")
OUT  <- file.path(ROOT, "group", "H4conn_covariate.csv")

stopifnot(file.exists(IN))
dt <- fread(IN)

sel <- dt[hypothesis == "H4" & window == "maint" & signal == "med" & content == "all"]
if (!nrow(sel)) stop("no rows match the H4 confirmatory cell in ", IN)

w <- dcast(sel, subject ~ mode, value.var = "z")
miss <- w[is.na(Decentered) | is.na(Analytic), subject]
if (length(miss)) {
  cat(sprintf("dropping %d subject(s) missing a mode: %s\n",
              length(miss), paste(miss, collapse = ", ")))
  w <- w[!is.na(Decentered) & !is.na(Analytic)]
}

w[, subid  := as.integer(sub("sub-0*", "", subject))]
w[, H4CONN := Decentered - Analytic]
setorder(w, subid)

fwrite(w[, .(subid, H4CONN)], OUT)
cat(sprintf("wrote %d subjects -> %s\n", nrow(w), OUT))
cat(sprintf("H4CONN  mean %+.4f  sd %.4f  range [%+.4f, %+.4f]\n",
            mean(w$H4CONN), sd(w$H4CONN), min(w$H4CONN), max(w$H4CONN)))
