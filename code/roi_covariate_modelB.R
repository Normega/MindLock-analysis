#!/usr/bin/env Rscript
# roi_covariate_modelB.R — the ROI covariate follow-ups, repeated on the Model B first level.
#
#   Rscript code/roi_covariate_modelB.R
#
# WHY. The Model B sweep re-ran H3 at the WHOLE-BRAIN level and found nothing. But the
# exploratory analyses that came closest under the registered model were not whole-brain: the
# rumination result rested on an ROI correlation and a small-volume correction, which carry a
# far lighter multiple-comparison burden. Those were never repeated under Model B, so "no
# covariate effect even with better reliability" was not yet an established claim — it was
# established for the whole-brain test only.
#
# The relevant measure is cope4 (Analytic reactivity), and it does improve under Model B:
# Spearman-Brown four-run reliability rises from 0.334 to 0.428 in left SPL/postcentral and
# from 0.406 to 0.466 in supramarginal/angular. That lifts the attenuation ceiling against a
# questionnaire from ~0.53 to ~0.60 — modest, not the near-tripling cope2 received, but in the
# right direction and worth testing rather than assuming.
#
# NO PERMUTATION TESTING IS NEEDED: these are ROI-mean correlations, not voxelwise maps.
#
# ROIs span the circularity spectrum deliberately (see the Method):
#   H2 cluster, L-insula sphere  — the ROIs the published exploratory analyses used; circular
#                                  with respect to H2, so optimistic, but operationally relevant
#   anatomical parcels           — independent of every contrast; the honest comparison
#
# Reported against the attenuation ceiling for each (cope, ROI) pair, using the Model B
# reliability and a stated questionnaire reliability of 0.85.
#
# Reads : fsl_results_modelB/A/*/fe/cope{2,3,4}.feat/, group/roi/, repo/Data/scalesWithComposite.csv
# Writes: group/roi_covariate_modelB.txt   (aggregate statistics only)
suppressPackageStartupMessages({ library(RNifti); library(data.table) })

ROOT <- Sys.getenv("MINDLOCK_ROOT", unset = "/media/normega/BigStore/Mindlock")
RES  <- file.path(ROOT, "fsl_results_modelB", "A")
ROI  <- file.path(ROOT, "group", "roi")
OUT  <- file.path(ROOT, "group", "roi_covariate_modelB.txt")
SCAL <- file.path(ROOT, "repo", "Data", "scalesWithComposite.csv")
QQ   <- 0.85     # questionnaire reliability, assumed and stated (not fitted)

subs <- sort(basename(list.dirs(RES, recursive = FALSE)))
subs <- subs[grepl("^sub-", subs)]
subs <- subs[vapply(subs, function(s)
  file.exists(file.path(RES, s, "fe/cope4.feat/cope1.nii.gz")), TRUE)]
stopifnot(length(subs) > 40)

ROIS <- list(
  "H2 cluster (circular)"          = file.path(ROI, "h2_cluster.nii.gz"),
  "L-insula sphere (circular)"     = file.path(ROOT, "figures/figdata/A/roi/sph1.nii.gz"),
  "L SPL/postcentral (indep.)"     = file.path(ROI, "spl_postc_L_anat.nii.gz"),
  "Supramarg/angular (indep.)"     = file.path(ROI, "smg_ang_anat.nii.gz"),
  "Insula, anatomical (indep.)"    = file.path(ROI, "ins_anat.nii.gz"))
miss <- names(ROIS)[!file.exists(unlist(ROIS))]
if (length(miss)) stop("missing ROI: ", paste(miss, collapse = ", "),
                       "\n  run: bash code/make_result_rois.sh A")
idx <- lapply(ROIS, function(p) which(as.vector(readNifti(p)) > 0.5))

COPES <- c("cope2 (interaction)" = 2L, "cope3 (Decentered react.)" = 3L,
           "cope4 (Analytic react.)" = 4L)
cat("reading Model B FE copes for", length(subs), "participants...\n")
V <- list()
for (cn in names(COPES)) {
  M <- matrix(NA_real_, length(subs), length(ROIS), dimnames = list(subs, names(ROIS)))
  for (i in seq_along(subs)) {
    v <- as.vector(readNifti(file.path(RES, subs[i],
           sprintf("fe/cope%d.feat/cope1.nii.gz", COPES[[cn]]))))
    for (rn in names(ROIS)) M[i, rn] <- mean(v[idx[[rn]]], na.rm = TRUE)
  }
  V[[cn]] <- M
}

# Model B reliabilities, read across from the per-model table so they cannot drift.
rel <- local({
  ln <- readLines(file.path(ROOT, "group", "reliability_icc_modelB.txt"))
  # Same parser as make_fig_reliability.R. The contrast label contains spaces, so the split
  # is on runs of 2+ spaces, and SB(4) is the sixth numeric field.
  rx <- paste0("^(.*?)\\s{2,}(\\S.*?)\\s{2,}(\\d+)\\s+(-?[\\d.]+)\\s+(-?[\\d.]+)",
               "\\s+(-?[\\d.]+)\\s+(-?[\\d.]+)\\s+(NA|-?[\\d.]+)\\s*$")
  m <- Filter(function(x) length(x) == 9 && grepl("^cope", x[2]),
              regmatches(ln, regexec(rx, ln, perl = TRUE)))
  if (!length(m)) stop("could not parse reliability_icc_modelB.txt")
  d <- rbindlist(lapply(m, function(x) data.table(cope = trimws(x[2]), roi = trimws(x[3]),
                                                  sb = as.numeric(x[7]))))
  function(cn, rn) {
    ck <- sub(" .*", "", cn)
    key <- c("H2 cluster (circular)" = "H2 cluster", "L-insula sphere (circular)" = "L-insula",
             "L SPL/postcentral (indep.)" = "L SPL", "Supramarg/angular (indep.)" = "Supramarg",
             "Insula, anatomical (indep.)" = "Insula, anatomical")[rn]
    v <- d[cope %like% ck & roi %like% key, sb]
    if (!length(v)) NA_real_ else v[1]
  }
})

S <- fread(SCAL)
S[, sid := sprintf("sub-%03d", as.integer(gsub("\\D", "", as.character(subid))))]
S[, RRS_total := RRS_brooding + RRS_reflection]
# Corrected composite (code/profile_score.R, DepEps winsorised), matching the whole-brain
# H3_risk maps and the registered-model ROI follow-ups. RISK_CSV overrides the path.
RCSV <- Sys.getenv("RISK_CSV", unset = file.path(ROOT, "group", "profileScore.csv"))
if (file.exists(RCSV)) {
  R <- fread(RCSV)
  R[, sid := sprintf("sub-%03d", as.integer(gsub("\\D", "", as.character(subid))))]
  S[R, on = "sid", profileScore := i.profileScore]
  cat("risk composite overlaid from", basename(RCSV), "\n")
}
COV <- c("Mindfulness (ffmq)" = "ffmq_total", "Rumination (RRS-10 total)" = "RRS_total",
         "Composite risk" = "profileScore")

res <- rbindlist(lapply(names(COPES), function(cn) rbindlist(lapply(names(ROIS), function(rn)
  rbindlist(lapply(names(COV), function(kv) {
    dt <- merge(data.table(sid = subs, y = V[[cn]][, rn]),
                S[, .(sid, x = get(COV[[kv]]))], by = "sid")
    dt <- dt[is.finite(x) & is.finite(y)]
    if (nrow(dt) < 20) return(NULL)
    ct <- cor.test(dt$x, dt$y); sb <- rel(cn, rn)
    data.table(cope = cn, roi = rn, cov = kv, n = nrow(dt), r = unname(ct$estimate),
               p = ct$p.value, ceiling = if (is.na(sb) || sb <= 0) NA_real_ else sqrt(sb * QQ))
  }))))))
res[, p_fdr := p.adjust(p, "BH")]

con <- file(OUT, "w"); wr <- function(...) { cat(sprintf(...), file = con); cat(sprintf(...)) }
wr("ROI covariate follow-ups on the MODEL B first level\n")
wr("Generated by code/roi_covariate_modelB.R. N = %d, %d tests, BH-adjusted.\n",
   length(subs), nrow(res))
wr("Aggregate statistics only; scalesWithComposite.csv is controlled-access.\n")
wr("Ceiling = sqrt(SB4_modelB * %.2f). Circular ROIs are optimistic by construction.\n\n", QQ)
wr("%-26s %-28s %-26s %4s %8s %8s %8s %8s\n",
   "cope", "ROI", "covariate", "n", "r", "p", "p_FDR", "ceiling")
for (i in order(res$p)) wr("%-26s %-28s %-26s %4d %+8.3f %8.3f %8.3f %8s\n",
  res$cope[i], res$roi[i], res$cov[i], res$n[i], res$r[i], res$p[i], res$p_fdr[i],
  if (is.na(res$ceiling[i])) "-" else sprintf("%.3f", res$ceiling[i]))
wr("\nSurviving FDR < .05: %d of %d\n", sum(res$p_fdr < .05, na.rm = TRUE), nrow(res))
wr("Largest |r| anywhere: %.3f (%s, %s, %s)\n", max(abs(res$r)),
   res$cope[which.max(abs(res$r))], res$roi[which.max(abs(res$r))], res$cov[which.max(abs(res$r))])
close(con); cat(sprintf("\nwrote %s\n", OUT))
