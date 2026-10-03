# Behavioural figures and tables

Outputs of `repo/Rcode/C2_Process_and_plot_behavioral_data.R`, run on
`repo/Data/BehavioralProcessed.csv`. These are the **behavioural** results;
whole-brain imaging figures live in the top-level `figures/`.

C2 writes here directly, so re-running it regenerates everything below in place.

## Reproducing

`MINDLOCK_ROOT` means the same thing here as in `code/config.sh`: the analysis
root containing `fmriprep/`, `FSL/` and the `repo/` subtree. On the Linux box one
variable covers every script in the project:

```bash
export MINDLOCK_ROOT=/media/normega/BigStore/Mindlock
Rscript repo/Rcode/C2_Process_and_plot_behavioral_data.R
```

Where the repository and imaging drive are separate volumes (e.g. Windows,
repo on `I:`, imaging on `G:`), override the two independently instead:
`MINDLOCK_REPO` and `MINDLOCK_IMAGING`.

C2 needs only `BehavioralProcessed.csv`, which is versioned — no imaging data and
no clinical scales, so this is reproducible from a clean clone. (Upstream, C1
regenerates that CSV from the E-Prime logs in `repo/Data/eprime/`, copies of the raw
logs with session dates and times redacted by `code/scrub_eprime_logs.R`.)

## Figure 1 panels

Figure 1 in the manuscript is composed from these; the design throughout is
2×2, **frame** (Analytic = "Judge" vs Decentered = "Sense") × **content**
(Neutral vs Suicide).

| File | Content |
|---|---|
| `Vividness_Rating.pdf` | Vividness by frame × content (sina + bar) |
| `Distress_Rating.pdf` | Distress by frame × content |
| `Ratings_Relationship.pdf` | Distress ~ vividness, facetted by frame × content |
| `Flanker_RT.pdf` | Flanker RT by frame × content |

## Supporting panels

| File | Content |
|---|---|
| `Generation_Duration.pdf` | Time to generate the image, by frame × content. Basis for the locked decision to use Maintenance-only as the primary reactivity model — suicidal images take ~0.9 s longer to generate (*p* = .010), so Generation is a condition-differential *construction* process. |
| `Ratings_Vividness_2x2.pdf` | Vividness→distress coupling: **frame as hue, content as facet** — the full 2×2. Replaces the former `Ratings_Vividness_x_Content.pdf`, which coloured by content and so collided with the reserved palette (see below). |
| `Ratings_Vividness_x_Frame.pdf` | Vividness→distress coupling collapsed over content. Now a marginal subset of the 2×2 above; retained as a simpler stepping-stone panel, and a candidate to drop. |
| `Flanker_RT_distribution.pdf` | RT distribution by congruency (half-eye + box + sina) |
| `Flanker_Accuracy.pdf` | Per-subject accuracy by congruency |

## Palette — reserved mapping

Hue encodes **cognitive mode** and nothing else, in every figure in this project,
behavioural and imaging alike:

| | colour | |
|---|---|---|
| Analytic | `#1E90FF` | dodgerblue |
| Decentered | `#FF8C00` | darkorange |

Every other factor is encoded by **position** (x-axis or facet), or where a second
visual channel is genuinely needed, by a neutral lightness pair
(`#9A9891` / `#4A4844`). Congruency in the flanker panels uses the neutral pair,
since it is already on the x-axis.

The rule exists because blue/orange previously meant three different things across
these panels — congruency, content, and frame — so a reader who learned the mapping
from one panel would misread the next. Adding a third and fourth hue was tested and
rejected: no four-hue set clears colour-vision-deficiency separation reliably
(the best candidate, purple/teal, reaches only ΔE 6.2 against orange under
tritanopia, versus ΔE 30 for blue/orange). Position is free; hue is not.

Statistical maps in the top-level `figures/` are the one deliberate exception: they
use a hot/cool scale for the sign of the effect, which is a different semantic
(direction, not condition).

## Model tables (`repo/Tables/`)

`sjPlot::tab_model` output from the mixed models in C2, all with `(1 | subid)`.

| File | Models |
|---|---|
| `Table1_Imagery_Ratings.html` | Generation duration, vividness, distress — interaction and additive forms |
| `Table2_Flanker_RT.html` | RT: congruency, congruency × frame, full three-way |
| `Table3_Flanker_ACC.html` | Accuracy: congruency, full three-way |
| `Table4_Ratings_Relationship.html` | Vividness predicting distress (standardised) |

## Motion QC (`repo/Data/`)

`motionQC.csv` plus `QC_MeanFD_perSubject.png`, `QC_PctScrubbed_perSubject.png` and
`QC_FD_Timeseries.png`, all produced by `repo/Rcode/C5_MotionQC.R`:

```bash
export MINDLOCK_ROOT=/media/normega/BigStore/Mindlock
Rscript repo/Rcode/C5_MotionQC.R
```

This replaces the MATLAB `Mindlock_QC_Motion.m` that shipped with the archived SPM
pipeline, so motion QC is now reproducible from a clean clone. FSL cannot supply
these metrics — FEAT runs with `mc=0` because fMRIPrep already did motion
correction, so no MCFLIRT parameters are generated. FD, DVARS, std_DVARS and RMSD
all come from the fMRIPrep confound TSVs; C5 only summarises them.

**Sample is n = 55, not 56.** The MATLAB version globbed `*confounds_timeseries.tsv`
without filtering by task. sub-093 contributed no `task-IMAGEN` runs but does have
four `task-MOT` runs of coincidentally identical length, so those were summarised as
if they were the study task, producing a spurious 56th row. C5 filters on
`task-IMAGEN`, which yields 55 — matching the N in every group `design.mat`. The
other 55 rows reproduce the MATLAB output exactly, field for field, so no other
participant was affected and no group result changes (group mean FD 0.1377 → 0.1382
mm). Quote 55 as the motion-QC sample.
