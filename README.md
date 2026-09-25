# MindLock — analysis code and reproducible behavioural analyses

Analysis code and the reproducible portion of the data for the MindLock study: a preregistered
task-fMRI experiment in which 56 adults with a history of recurrent suicidal depression held
personal suicidal and neutral images under an analytic and a decentered stance.

**Preregistration (OSF):** <https://osf.io/xctf6/overview> ·
anonymised view for peer review:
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
| **Analyses** | Block-level distress and vividness ratings (2 × 2), the multilevel models of those ratings and of the trial-level flanker task, and the per-participant behavioural covariates |
| **Figure** | Figure 1 (behavioural) |
| **Data used** | `repo/Data/BehavioralProcessed.csv`, `repo/Data/motionQC.csv` |
| **Command** | `bash code/reproduce_R.sh --stage behavioural` |

The driver regenerates each output and then **diffs it against the committed one**, so a
divergence is reported as `DIFFERS` rather than passing silently.

### Requires controlled-access data

Everything else: the first- and group-level FSL models (H1–H3), the connectivity, AAL-90 and
LEiDA analyses (H4, H5, E1, E2), the reliability work, and Figures 2–4 and the supplementary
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

---

## Quick start

```bash
git clone https://github.com/Normega/MindLock-analysis.git
cd MindLock-analysis
export MINDLOCK_ROOT="$PWD"

bash code/reproduce_R.sh --check              # preflight: reports what is present
bash code/reproduce_R.sh --stage behavioural  # the reproducible path
```

`MINDLOCK_ROOT` must point at the repository root. The scripts default to the path of the
original analysis machine (`/media/normega/BigStore/Mindlock`), so set it explicitly.

### Reference environment

R packages are installed as system `.deb` packages from the
[r2u](https://eddelbuettel.github.io/r2u/) repository rather than with `install.packages()`;
see [`code/setup_R.sh`](code/setup_R.sh). There is no `renv` lockfile, because `renv`
conflicts with that approach.

**Verified 2026-09-25** on R 4.6.1 (2026-06-24), Linux: `--stage behavioural` in a fresh
clone of this repository, ok 4 / differs 0 / failed 0. Figure 1 is regenerated but not
byte-compared, because font rendering varies between machines.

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

`psych` and `readxl` are needed only by `code/profile_score.R`, which rebuilds the
preregistered composite from the controlled-access questionnaire workbooks. Their absence
disables that one script and nothing else.

---

## Why the clinical data is withheld

The trait questionnaires (FFMQ, RRS-10, WBSI, PHQ-9, Beck Suicide Ideation worst-point, TAFS
suicidal thoughts), the composite suicide-risk score derived from them, and the clinician
codings of the action content of each participant's suicidal image are **pseudonymised, not
anonymised**. The participants are a known clinical cohort recruited on a history of
recurrent suicidal depression; the records remain linkable, and under the GDPR they remain
personal data. Consent to take part in the study was not consent to public release.
Affine-transforming the values is not protection: the transform is invertible, and it
preserves each participant's rank on suicide risk either way.

The same reasoning covers the FSL design matrices, which carry those covariates in column 2
paired with a subject-ID list in matching row order, and the per-subject imaging
derivatives. None of them are here.

`repo/Data/BehavioralProcessed.csv` **is** included because it is categorically different:
trial-level ratings, reaction times and accuracy recorded during the task — task-evoked
state measures, carrying no trait clinical scores, no demographics and no free text.
`repo/Data/motionQC.csv` holds derived head-motion summaries, and is also the public record of
the analysis sample.

---

## Requesting the controlled data

The imaging derivatives and the clinical measures are available to researchers on request,
under a data-sharing agreement.

- **Contact:** `norman@radlab.zone`
- **Please state:** who you are and your affiliation, the analysis you intend to run, where
  the data would be held and for how long, and your own institution's ethics approval or a
  statement of why one is not required.

**Terms.** The protocol was approved by the Regional Committee for Medical and Health
Research Ethics South-East Norway (IRB00001871), and a Data Protection Impact Assessment was
endorsed by the Norwegian Centre for Research Data. Release is governed by those approvals:
recipients agree not to attempt re-identification, not to redistribute, and to hold the data
within the European Economic Area or under equivalent safeguards.

Requests are answered whether or not they are granted; if a request is refused, you will be
told why.

---

## Layout

```
code/                 every analysis script — R, shell and Python, imaging included
repo/Data/            the two publishable data files
figures/              rendered figures
group/                aggregate results (.txt): means, SDs, test statistics
```

Two conventions in `code/` are worth knowing, because both exist to stop numbers going stale:

1. **Statistics are computed, never typed.** Where a script reports a number, that script
   derives it. Hardcoded values drift the moment an analysis changes and nothing catches it.
2. **Regenerated output is diffed against committed output.** That is what
   `reproduce_R.sh` does, and it is the only reason drift is detectable at all.

This repository is a curated snapshot of a private working repository, refreshed by
`code/sync_public.sh` from an explicit allowlist. It has no history in common with the
private one.

---

## Licence

Code (everything under `code/`) is released under the MIT licence; see [`LICENSE`](LICENSE).
Everything else — the data in `repo/Data/`, the aggregate results in `group/`, the figures
and this README — is released under Creative Commons Attribution 4.0 International
(CC BY 4.0); see [`LICENSE-docs`](LICENSE-docs). The controlled-access data are not covered
by either licence and are available only as described above.

## Citation

The manuscript is in preparation; this section will carry the citation on publication.
Until then, please cite the preregistration: <https://osf.io/xctf6>.
