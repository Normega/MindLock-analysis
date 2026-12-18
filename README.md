# MindLock — analysis code and reproducible behavioural analyses

Analysis code and the public task data for the MindLock study: a preregistered
task-fMRI experiment in which 56 adults with a history of recurrent suicidal depression held
personal suicidal and neutral images under an analytic and a decentered mode.

**Preregistration (OSF), anonymised view:**
<https://osf.io/xctf6/overview?view_only=19877b5c905c4e18952ac76e5cb3b049>

The preregistration is the only part of the project held on OSF. Everything else — code,
publishable data, aggregate results and figures — is here. The manuscript and its supplement,
which itemise every departure from the preregistration and map each reported number to the
output file that produced it, will be added on publication.

---

## What you can and cannot reproduce here

Read this before you clone. This repository does **not** contain the imaging or clinical
data, and most of the analyses in the manuscript cannot run without them. That is deliberate,
and it is stated here so that nobody discovers it by hitting an error.

### Runs end to end from what is in this repository

| | |
|---|---|
| **Starts from** | The raw E-Prime task logs, one per run (`repo/Data/eprime/`, 221 runs, 56 participants) |
| **Rebuilds** | `repo/Data/BehavioralProcessed.csv`, the trial-level table every behavioural analysis reads |
| **Analyses** | Block-level distress and vividness ratings (2 × 2), the multilevel models of those ratings and of the trial-level flanker task, and the per-participant behavioural covariates |
| **Figures and tables** | Figure 3 (`figures/Figure1_behavioural.png`), and the behavioural figures and tables in `repo/Figures/` and `repo/Tables/` |
| **Command** | `bash code/reproduce_R.sh --stage behavioural` |

The driver regenerates each output and then **diffs it against the committed one**, so a
divergence is reported as `DIFFERS` rather than passing silently. The first step parses
the logs and compares the result with the committed `BehavioralProcessed.csv`, so the
published logs are checked to be the ones analysed.

The task program itself is in `repo/Task/` (E-Prime 2; opens in E-Studio).

### Requires controlled-access data

Everything else: the first- and group-level FSL models (H1–H3), the connectivity, AAL-90 and
LEiDA analyses (H4, H5, E1, E2), the reliability work, and Figures 4–6 and the supplementary
figures. **The code for all of it is here** — every imaging script is included, and nothing
has been withheld from `code/`. What is missing is the derivatives it consumes.

Running `--stage inputs`, `--stage analyses` or `--stage figures` without those derivatives
prints what is required and skips, rather than failing with a stack trace:

```
== STAGE 2  analyses — SKIPPED, imaging derivatives absent
   stage analyses    skipped — needs fsl_results/, group/connectivity/, group/leida/ (controlled access)
```

The aggregate results of those analyses — the means, SDs and test statistics quoted in the
manuscript — **are** included, as the `.txt` files under `group/`, so the reported numbers
can be checked without holding the data.

### Manuscript figures

File names predate the final figure order, so use this table rather than the names.

| Figure | File | Made by | Runs from this repository? |
|---|---|---|---|
| 1 Participant flow | `repo/Figures/Participant_Flow.pdf` | drawn by hand from the screening log | not applicable |
| 2 Task design | `figures/Figure_task.png` | `Rscript code/make_fig_task.R` | yes |
| 3 Ratings | `figures/Figure1_behavioural.png` | `code/make_fig1_behavioural.R` (`--stage behavioural`) | yes |
| 4 Main effects | `figures/Figure2_maineffects.png` | `code/make_fig2_maineffects.R` | no: imaging maps |
| 5 Mode × content (H2) | `figures/Figure3_H2_A.png` | `code/make_fig3.R A` | no: imaging maps |
| 6 Prefrontal coupling | `figures/Figure4_coupling.png` | `code/make_fig4_coupling.R` | no: per-participant extracts |

---

## Quick start

```bash
# from the root of a copy of this repository
export MINDLOCK_ROOT="$PWD"

bash code/reproduce_R.sh --check              # preflight: reports what is present
bash code/reproduce_R.sh --stage behavioural  # the reproducible path
```

`MINDLOCK_ROOT` must point at the repository root. The scripts default to the path of the
original analysis machine, so set it explicitly.

### Reference environment

R packages are installed as system `.deb` packages from the
[r2u](https://eddelbuettel.github.io/r2u/) repository rather than with `install.packages()`;
see [`code/setup_R.sh`](code/setup_R.sh). There is no `renv` lockfile, because `renv`
conflicts with that approach.

**Verified 2026-10-02** on R 4.6.1 (2026-06-24), Linux: `--stage behavioural` in a clean
copy of this repository, ok 6 / differs 0 / failed 0, starting from the raw logs.
`BehavioralProcessed.csv` and the four tables in `repo/Tables/` regenerate byte-identically.
Figure 3 and the PDFs in `repo/Figures/` are regenerated but not byte-compared, because
font rendering and embedded timestamps vary between machines.

**Verified 2026-10-08** on Windows, R 4.5.2 (2025-10-31): `--stage behavioural` in a fresh
clone of this repository, ok 6 / differs 0 / failed 0, with `BehavioralProcessed.csv` again
rebuilt byte-identically from the raw logs.

Package versions on R 4.6.1 (2026-06-24), Linux, as of 2026-08-18:

| Package | Version | | Package | Version |
|---|---|---|---|---|
| data.table | 1.18.4 | | ggdist | 3.3.3 |
| RNifti | 1.9.0 | | gridExtra | 2.3.1 |
| lme4 | 2.0.6 | | dplyr | 1.2.1 |
| lmerTest | 3.2.1 | | tidyr | 1.3.2 |
| emmeans | 2.0.4 | | psych | 2.6.5 |
| ggplot2 | 4.0.3 | | readxl | 1.5.0 |
| cowplot | 1.2.0 | | ggrepel | 0.9.8 |
| ggforce | 0.5.0 | | ggpubr | 1.0.0 |
| rprime | 0.1.3 | | tidyverse | 2.0.0 |
| wrapr | 2.1.0 | | | |

Parsing the raw logs (`repo/Rcode/C1_Read_eprime_data.R`) also needs `rprime`, `tidyverse`
and `wrapr`. Without them, `--stage behavioural` starts from the committed
`BehavioralProcessed.csv` and says so.

`psych` and `readxl` are needed only by `code/profile_score.R`, which rebuilds the
preregistered composite from the controlled-access questionnaire workbooks. Their absence
disables that one script and nothing else.

---

## What is public and what is not

The line is drawn between **task data** and **clinical data**. Task data are public.
Clinical data, and anything that could link a participant to records outside this study,
are not.

| Public here (task data) | Never public (clinical data and outside identifiers) |
|---|---|
| Raw E-Prime task logs, session dates and times removed (`repo/Data/eprime/`) | Questionnaires: FFMQ, RRS-10, WBSI, PHQ-9, Beck Suicide Ideation worst-point, TAFS suicidal thoughts |
| Trial-level ratings, reaction times and accuracy (`repo/Data/BehavioralProcessed.csv`) | The composite suicide-risk score, and clinician codings of each participant's suicidal image |
| Head-motion summaries, the record of the analysis sample (`repo/Data/motionQC.csv`) | Diagnoses, history, demographics and any free text |
| Group-level results: means, SDs and test statistics (`group/*.txt`) | Imaging data and per-participant imaging derivatives, including FSL design matrices |
| | National identity numbers, names, contact details, health-record links, and session dates |

The only identifier in the public files is the study's own pseudonym (`sub-NNN`). It is
local to this study: it appears in no other record, and the key that links it to a person
is held under the study's data-protection approvals and is never shared.

**Why the task data can be public.** They are measures recorded during the task: how
distressing and vivid each image was, response times and accuracy. They carry no trait
clinical scores, no demographics and no free text. Participants consented to the sharing of
de-identified data. The one indirect identifier in the raw logs, the session date and clock
time, is replaced with `REDACTED` by `code/scrub_eprime_logs.R`; nothing the analysis reads
was changed. E-Prime's binary `.edat2` files and its timing-audit reports are not included,
because both record the session date.

**Why the clinical data cannot be.** The questionnaire scores, the risk composite and the
image codings describe a known clinical cohort recruited on a history of recurrent suicidal
depression. They are pseudonymised, not anonymised: combined with other information, a
participant could be recognised, so under the GDPR they remain personal health data, and
their release is governed by the study's ethics and data-protection approvals.
Transforming the values does not help: an affine transform can be reversed, and it keeps
each participant's rank on suicide risk. The same applies to the FSL design matrices,
which carry those scores beside a subject list, and to the per-participant imaging
derivatives. None of them are here.

---

## Requesting the controlled data

The imaging derivatives and the clinical measures are available to researchers on request,
under a data-sharing agreement.

- **Contact:** the corresponding author; contact details are in the article.
- **Please state:** who you are and your affiliation, the analysis you intend to run, where
  the data would be held and for how long, and your own institution's ethics approval or a
  statement of why one is not required.

**Terms.** The protocol was approved by a regional committee for medical and health research
ethics, and a Data Protection Impact Assessment was endorsed by the national research-data
authority (names withheld during peer review). Release is governed by those approvals:
recipients agree not to attempt re-identification, not to redistribute, and to hold the data
within the European Economic Area or under equivalent safeguards.

Requests are answered whether or not they are granted; if a request is refused, you will be
told why.

---

## Layout

```
code/                 every analysis script — R, shell and Python, imaging included
repo/Data/            the trial-level behavioural table and the head-motion summaries
repo/Data/eprime/     the raw E-Prime task logs, one per run, session dates redacted
repo/Rcode/           the behavioural pipeline: log parsing (C1), behavioural figures
                      and tables (C2), head-motion QC from fMRIPrep confounds (C5)
repo/Figures/         behavioural figures (C2)
repo/Tables/          behavioural tables (C2)
repo/Task/            the E-Prime task program
figures/              rendered figures
group/                aggregate results (.txt): means, SDs, test statistics
```

Two conventions in `code/` are worth knowing, because both exist to stop numbers going stale:

1. **Statistics are computed, never typed.** Where a script reports a number, that script
   derives it. Hardcoded values drift the moment an analysis changes and nothing catches it.
2. **Regenerated output is diffed against committed output.** That is what
   `reproduce_R.sh` does, and it is the only reason drift is detectable at all.

This repository is a curated snapshot of a private working repository, refreshed from an
explicit allowlist and screened before each release for design matrices, imaging volumes,
per-participant clinical values and unredacted session dates.

---

## Licence

Code (everything under `code/`) is released under the MIT licence; see [`LICENSE`](LICENSE).
Everything else — the data in `repo/Data/`, the aggregate results in `group/`, the figures
and this README — is released under Creative Commons Attribution 4.0 International
(CC BY 4.0); see [`LICENSE-docs`](LICENSE-docs). The controlled-access data are not covered
by either licence and are available only as described above.

## Citation

The manuscript is in preparation; this section will carry the citation on publication.
Until then, please cite the preregistration:
<https://osf.io/xctf6/overview?view_only=19877b5c905c4e18952ac76e5cb3b049>.
