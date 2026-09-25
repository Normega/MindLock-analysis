#!/usr/bin/env Rscript
# make_behav_covariates.R — participant-level behavioural REACTIVITY covariates.
#
# The covariates used so far have all been traits (mindfulness, rumination, risk) or resting
# connectivity. These are STATE measures from the same trials as the imaging: how much a
# participant's distress or vividness actually changed from neutral to suicidal imagery,
# separately within each mode, plus the interaction between them.
#
# That matching matters. Brain reactivity within Analytic is tested against BEHAVIOURAL
# reactivity within Analytic, and likewise for Decentered and for the interaction — so each
# test pairs a brain contrast with the behavioural quantity it is supposed to reflect, rather
# than with a dispositional score measured months apart.
#
# Reliability (ICC across the four runs -> Spearman-Brown, n = 53 with complete runs):
#   distress reactivity Decentered 0.834 | Analytic 0.822 | interaction 0.803
#   vividness reactivity Decentered 0.360 | Analytic 0.678 | interaction 0.252
# The distress measures are the strongest covariates available in this dataset. Note the
# distress INTERACTION stays reliable (0.803) even though it is a difference of differences —
# the difference-score problem depends on the parents' reliability and correlation, not on
# subtraction as such.
#
# Writes: group/behav_covariates.csv  (subid + six columns; aggregate per participant)
suppressPackageStartupMessages(library(data.table))
ROOT <- Sys.getenv("MINDLOCK_ROOT", unset = "/media/normega/BigStore/Mindlock")
D <- fread(file.path(ROOT, "repo/Data/BehavioralProcessed.csv"))
D <- D[trial_type == "FullBlock" & !is.na(imgrating) & !is.na(afrating)]
D[, mode := ifelse(frame == "Sense", "Dec", "Ana")]
W <- dcast(D[, .(a = mean(afrating), v = mean(imgrating)), by = .(subid, mode, content)],
           subid ~ mode + content, value.var = c("a", "v"))
W <- W[complete.cases(W)]
out <- W[, .(subid = as.integer(sub("sub-0*", "", subid)),
             d_react_dec = a_Dec_S - a_Dec_N, d_react_ana = a_Ana_S - a_Ana_N,
             v_react_dec = v_Dec_S - v_Dec_N, v_react_ana = v_Ana_S - v_Ana_N)]
out[, `:=`(d_inter = d_react_dec - d_react_ana, v_inter = v_react_dec - v_react_ana)]

# FRAME covariates: the behavioural effect of mode itself, collapsed over content
# (Decentered - Analytic). Added 2026-08-16 to test whether a participant's behavioural
# response to the frame manipulation predicts their neural frame main effect. The six
# covariates above are all CONTENT differences and cannot address that: they are matched
# to reactivity contrasts, not to the frame contrast.
#   d_frame < 0 means decentering reduced distress for that participant
#   v_frame > 0 means decentering raised vividness for that participant
W2 <- dcast(D[, .(a = mean(afrating), v = mean(imgrating)), by = .(subid, mode)],
            subid ~ mode, value.var = c("a", "v"))
W2 <- W2[complete.cases(W2)]
W2[, subid := as.integer(sub("sub-0*", "", subid))]
out <- merge(out, W2[, .(subid, d_frame = a_Dec - a_Ana, v_frame = v_Dec - v_Ana)],
             by = "subid", all.x = TRUE)
fwrite(out, file.path(ROOT, "group", "behav_covariates.csv"))
cat(sprintf("wrote group/behav_covariates.csv — %d participants\n", nrow(out)))
