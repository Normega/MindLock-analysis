#!/usr/bin/env Rscript
# =============================================================================
# table1_participants.R — participant characteristics for main-text Table 1.
#
#   SCALEDATA=/path/to/ScaleData Rscript code/table1_participants.R
#
# Restricted to the ANALYSED imaging sample (the 56 participants in
# group/A/H1_SuiVsNeu/design.keep), not the 73 who completed baseline, because
# Table 1 has to describe the people the results are about.
#
# CODEBOOK RESOLVED 2026-08-31, from the study's own data-entry forms plus two
# data-driven decodes. Every mapping below is evidenced, not assumed:
#   gender          0 = Female, 1 = Male. Decoded by cross-referencing
#                   eligible_deidentified.xlsx, which stores gender as TEXT, against
#                   the numeric column here: 50 Female -> 0, 19 Male -> 1.
#   marital_status  Dropdown order, 1 = "I et forhold" ... 8 = "Enke/enkemann";
#                   code 8 is unobserved. Corroborated by who_live_with (code 3
#                   "Singel" -> 14/15 living alone; code 4 "Samboer" -> 4/4 with a
#                   samboer; code 5 "Gift" -> lives with husband).
#   has_children    1 = Ja, 2 = Nei. Ja is the first radio on the form, and the
#                   conditional children_number is populated for 10/11 of code 1
#                   and 0/42 of code 2.
#   current_psychotherapy  1 = Ja, 2 = Nei. psychotherapy_kind_desc carries a therapy
#                   type for 16/17 of code 1 against 12/36 of code 2.
#   selfharm        NOT a lifetime episode count. It is item 2 of the Suicide
#                   Tracking Scale — "Ønsket du å skade deg selv?", past week, 0-4 —
#                   administered as a safety screen. All six STS items are here, in
#                   form order, and NO participant scored above 2 on any of them
#                   because higher scorers were excluded at screening. Low values are
#                   the intended result of the screen, not a contradiction of the
#                   lifetime inclusion criterion, which is evidenced in the screening
#                   file instead (three_or_more_last_five_years: Yes for all 56).
#
# PRIVACY. baseline_combined.xlsx is NOT pseudonymised: it carries date_of_birth,
# mobile_number, email, address, contact_name, gp_name and gp_contact. This script
# reads it and writes AGGREGATE STATISTICS ONLY — counts, means, SDs, ranges. No
# participant-level value, and no free-text field, is written to the output. The
# output file is safe to track; the workbook is not and lives under the gitignored
# ScaleData/.
#
# WHAT IS DELIBERATELY NOT TABULATED, and why:
#
#   degree            FREE TEXT, all 51 values distinct, naming courses and
#                     institutions. Identifying in combination and only ~half
#                     classifiable by keyword. DROPPED rather than categorised.
#   type_of_work      FREE TEXT, but the form instructs "Hvis utenfor arbeid, skriv
#                     arbeidsledig", so non-employment is self-labelled in fixed
#                     words. An employment-status row is derived by keyword below;
#                     no free text is written out.
#   ethnicity_1       a single level across the whole sample, so it carries no
#                     information as a table row. Worth one sentence in Methods
#                     instead, once someone confirms what the level means.
#
# Writes: group/table1_participants.txt  (aggregate only)
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(readxl) })
ROOT   <- Sys.getenv("MINDLOCK_ROOT", unset = "/media/normega/BigStore/Mindlock")
SCALED <- Sys.getenv("SCALEDATA", unset = file.path(ROOT, "ScaleData"))
WB     <- file.path(SCALED, "baseline_combined.xlsx")
if (!file.exists(WB)) stop("set SCALEDATA to the directory holding baseline_combined.xlsx")

con <- file(file.path(ROOT, "group", "table1_participants.txt"), "w"); sink(con, split = TRUE)
cat("Table 1 — participant characteristics, analysed imaging sample\n")
cat("Aggregate statistics only; baseline_combined.xlsx is controlled-access and is not\n")
cat("distributed. Generated:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")

key <- function(x) sprintf("sub-%03d", as.integer(gsub("\\D", "", as.character(x))))
keep <- readLines(file.path(ROOT, "group", "A", "H1_SuiVsNeu", "design.keep"))
S <- as.data.table(read_excel(WB)); S[, sid := key(study_ID)]
A <- S[sid %in% keep]
cat(sprintf("analysed sample: %d of %d baseline completers matched\n\n", nrow(A), nrow(S)))

# AGE AND GENDER COME FROM THE SCREENING FILE, not from baseline_combined.xlsx.
# eligible_deidentified.xlsx covers all 104 people who met the eligibility criteria, so it
# has age and gender for every one of the analysed participants, whereas the baseline
# workbook is missing three of them entirely and several ages besides. Reporting age at
# n = 49 when it is known for all 56 would understate the table for no reason. Everything
# else in Table 1 is baseline-derived and stays at its own denominator.
SCR <- file.path(SCALED, "eligible_deidentified.xlsx")
if (file.exists(SCR)) {
  E <- as.data.table(read_excel(SCR)); E[, sid := key(StudyID)]
  E <- E[sid %in% keep]
  ag <- suppressWarnings(as.numeric(E$age)); ag <- ag[is.finite(ag)]
  cat("=== DEMOGRAPHIC, from the screening file (complete for the analysed sample) ===\n")
  cat(sprintf("  %-34s %.1f (%.1f)   range %.0f-%.0f   n = %d\n",
              "Age, years - M (SD)", mean(ag), sd(ag), min(ag), max(ag), length(ag)))
  gv <- E$gender
  if (is.numeric(gv)) gv <- ifelse(gv == 0, "Female", ifelse(gv == 1, "Male", NA))
  tb <- table(gv, useNA = "no")
  cat(sprintf("  %-34s %s   (n = %d, %d missing)\n", "Gender",
              paste(sprintf("%s: %d", names(tb), as.integer(tb)), collapse = "; "),
              sum(tb), nrow(E) - sum(tb)))
  cat(sprintf("  matched from the screening file: %d of %d\n\n", nrow(E), length(keep)))
} else {
  cat("NOTE: eligible_deidentified.xlsx not found — age and gender fall back to the\n")
  cat("      baseline denominators below, which are smaller. See the denominators section.\n\n")
}

num <- function(lab, v, dp = 1) {
  if (!v %in% names(A)) { cat(sprintf("  %-34s %s\n", lab, "FIELD ABSENT")); return(invisible()) }
  x <- suppressWarnings(as.numeric(A[[v]])); x <- x[is.finite(x)]
  if (!length(x)) { cat(sprintf("  %-34s %s\n", lab, "no usable values")); return(invisible()) }
  cat(sprintf("  %-34s %.*f (%.*f)   range %.*f-%.*f   n = %d\n",
              lab, dp, mean(x), dp, sd(x), dp, min(x), dp, max(x), length(x)))
}
cnt <- function(lab, v) {
  if (!v %in% names(A)) { cat(sprintf("  %-34s %s\n", lab, "FIELD ABSENT")); return(invisible()) }
  t <- table(as.character(A[[v]]), useNA = "no")
  cat(sprintf("  %-34s %s   (n = %d, %d missing)\n", lab,
              paste(sprintf("code %s: %d", names(t), as.integer(t)), collapse = "; "),
              sum(t), sum(is.na(A[[v]]))))
}

# WINSORISED, not dropped (changed 2026-08-31). Values of 40 and 99 are not implausible
# and are not missing: they mean "many, and I could not tell where one episode ended and
# the next began". Setting them to NA discards seven participants who are precisely the
# most recurrent, biasing the count DOWN at the end that matters. They are instead
# winsorised to the highest countable value observed, which preserves their rank at the
# ceiling without inventing a number.
#
# NOTE: code/profile_score.R still applies the OLD >= 40 -> NA rule to the same variable.
# That is deliberate and must stay in step with the composite decision — changing it
# shifts profileScore, hence the `risk` covariate, hence the H3_risk_* group tests.
# Do not "fix" that line here; change it when the composite is re-run.
if ("how_many_depEP" %in% names(A)) {
  x <- suppressWarnings(as.numeric(A$how_many_depEP))
  cap <- max(x[is.finite(x) & x < 40], na.rm = TRUE)
  n_w <- sum(is.finite(x) & x >= 40)
  A[, how_many_depEP := pmin(suppressWarnings(as.numeric(how_many_depEP)), cap)]
  cat(sprintf("NOTE: %d depressive-episode counts of 40/99 ('too many to individuate')\n", n_w))
  cat(sprintf("      winsorised to the highest countable value, %d.\n\n", cap))
}

lab <- function(v, map) {
  x <- as.character(A[[v]]); t <- table(x, useNA = "no")
  paste(sprintf("%s: %d", ifelse(names(t) %in% names(map), map[names(t)], names(t)),
                as.integer(t)), collapse = "; ")
}
row <- function(l, s, n, miss) cat(sprintf("  %-34s %s   (n = %d, %d missing)\n", l, s, n, miss))

cat("=== DEMOGRAPHIC ===\n")
num("Age, years — M (SD)", "age", 1)
G <- c("0" = "Female", "1" = "Male")
row("Gender", lab("gender", G), sum(!is.na(A$gender)), sum(is.na(A$gender)))
M <- c("1"="in a relationship","2"="not in a relationship","3"="single","4"="cohabiting",
       "5"="married","6"="separated","7"="divorced","8"="widowed")
row("Marital status", lab("marital_status", M), sum(!is.na(A$marital_status)), sum(is.na(A$marital_status)))
YN <- c("1" = "yes", "2" = "no")
row("Has children", lab("has_children", YN), sum(!is.na(A$has_children)), sum(is.na(A$has_children)))

# Employment from the free-text occupation field, by the form's own instruction to
# write "arbeidsledig" when out of work. Counts only; no free text leaves this script.
if ("type_of_work" %in% names(A)) {
  w <- tolower(trimws(as.character(A$type_of_work))); w[!nzchar(w)] <- NA
  pat <- c(unemployed = "arbeidsledig|arbeidsl", student = "student|studer",
           `sick leave/disability` = "sykemeld|sykmeld|ufør|uforetrygd|trygd",
           retired = "pensjon")
  hit <- sapply(pat, function(p) grepl(p, w) & !is.na(w))
  emp <- sum(!apply(hit, 1, any) & !is.na(w))
  parts <- c(sprintf("employed: %d", emp),
             sprintf("%s: %d", names(pat), colSums(hit)))
  row("Employment status", paste(parts[grepl(": [1-9]", parts)], collapse = "; "),
      sum(!is.na(w)), sum(is.na(w)))
}

cat("\n=== CLINICAL HISTORY ===\n")
num("Depressive episodes (winsorised)", "how_many_depEP", 1)
num("Age at first depressive episode", "age_dep_ep1", 1)
row("In psychotherapy", lab("current_psychotherapy", YN),
    sum(!is.na(A$current_psychotherapy)), sum(is.na(A$current_psychotherapy)))

cat("\n=== SUICIDE TRACKING SCALE, past week (0-4) ===\n")
cat("  Safety screen at baseline. Participants scoring 3+ were excluded, so the\n")
cat("  ceiling at 2 is the screening rule, not a property of the population.\n")
sts <- c(better_off_dead = "1 Better off dead / wished dead",
         selfharm = "2 Wanted to harm yourself",
         suicide_thoughts = "3 Thought about suicide",
         plan_suicide = "4 Planned suicide",
         prepare_suicide = "5 Took steps to prepare",
         intentional_selfharm = "6 Deliberately self-harmed")
for (v in names(sts)) if (v %in% names(A)) {
  x <- suppressWarnings(as.numeric(A[[v]])); x <- x[is.finite(x)]
  cat(sprintf("  %-34s %.2f (%.2f)   max %d   n = %d\n", sts[v], mean(x), sd(x), max(x), length(x)))
}

cat("\n=== SYMPTOM SEVERITY (scored scales) ===\n")
sc <- file.path(ROOT, "repo", "Data", "scalesWithComposite.csv")
if (file.exists(sc)) {
  SC <- fread(sc); SC[, sid := key(subid)]
  B <- SC[sid %in% keep]
  for (v in c("PHQ", "BeckWorst", "SUIS", "RRS_brooding", "RRS_reflection", "ffmq_total")) {
    if (!v %in% names(B)) next
    x <- suppressWarnings(as.numeric(B[[v]])); x <- x[is.finite(x)]
    # PHQ-9 items are stored 1-4 in baseline_combined.xlsx; the standard scoring is
    # 0-3 per item (total 0-27), so subtract 9 from the item sum (2026-12-18).
    if (v == "PHQ") x <- x - 9
    cat(sprintf("  %-34s %.1f (%.1f)   range %.0f-%.0f   n = %d\n",
                v, mean(x), sd(x), min(x), max(x), length(x)))
  }
} else cat("  scalesWithComposite.csv absent\n")

cat("\n=== SUICIDAL IMAGERY (baseline interview) ===\n")
for (v in c("image_vivid", "image_stressful", "image_intrusiveness", "image_difficulty",
            "image_frequency_last_month", "image_frequency_when_depressed")) num(v, v, 1)

cat("\n=== NOT TABULATED, and why ===\n")
cat("  degree: free text, all values distinct, naming courses and institutions.\n")
cat("    Identifying in combination and only ~half classifiable by keyword. Dropped.\n")
cat("  ethnicity_1: a single level across the sample, so uninformative as a table row.\n")
cat("    Worth one sentence in the Methods once the level is confirmed.\n")

cat("\n=== DENOMINATORS — read before quoting any row ===\n")
cat(sprintf("1. BASELINE COVERAGE. %d of the %d analysed participants have a baseline record.\n",
            nrow(A), length(keep)))
cat(sprintf("   Rows drawn from baseline_combined.xlsx therefore describe %d people, not %d.\n",
            nrow(A), length(keep)))
cat("   AGE AND GENDER ARE THE EXCEPTION: both are complete for all 56 from the screening\n")
cat("   file (eligible_deidentified.xlsx) and should be reported at n = 56 in the manuscript.\n")
cat("2. SUICIDE TRACKING SCALE. The ceiling at 2 is the exclusion rule, not the population.\n")
cat("   Participants scoring 3+ on any item were screened out for safety. Report these rows\n")
cat("   as evidence the sample was clinically non-acute at baseline, NOT as a description of\n")
cat("   lifetime risk. The lifetime inclusion criterion is evidenced separately in the\n")
cat("   screening file: three_or_more_last_five_years = Yes for all 56.\n")
cat("3. DEPRESSIVE EPISODES are winsorised, not dropped; see the note above the table.\n")

sink(); close(con)
