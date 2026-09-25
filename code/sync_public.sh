#!/usr/bin/env bash
# =============================================================================
# sync_public.sh — refresh the public snapshot from this private working tree.
#
#   bash code/sync_public.sh                       # to the default destination
#   bash code/sync_public.sh --dest /path/to/repo
#   bash code/sync_public.sh --dry-run             # list what would be copied
#
# WHY AN ALLOWLIST. A denylist fails silently the first time someone adds a new
# kind of file: the file is simply not excluded, and it ships. An allowlist fails
# loudly — a new file is not copied until someone adds it here, and adding it
# forces the question "is this safe to publish?" to be asked out loud.
#
# WHY A SEPARATE REPOSITORY AND NOT A BRANCH OR A FORK. Per-subject clinical
# covariates are in THIS repository's git HISTORY: 76 design.mat files carry a
# clinical covariate in column 2, and 78 design.keep plus 11 design.keep.all
# files list the subject IDs in the same row order. Deleting them from the tip
# does not remove them from history, so the public repository must be a fresh
# snapshot with no shared ancestry. Never `git remote set-url` the private repo
# to a public one, and never fork it. See HANDOFF_public_repo.md §0 and §2.
#
# The destination is initialised with `git init` on first run and is NOT pushed
# by this script. Inspect it, then push by hand.
# =============================================================================
set -euo pipefail
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SRC="$(cd "$SCRIPTDIR/.." && pwd)"
DEST="${MINDLOCK_PUBLIC:-$(dirname "$SRC")/MindLock-analysis}"
DRY=0

while [ $# -gt 0 ]; do
  case "$1" in
    --dest)     DEST="${2:?--dest needs a path}"; shift ;;
    --dry-run)  DRY=1 ;;
    *) echo "unknown argument: $1" >&2; exit 2 ;;
  esac; shift
done

[ "$SRC" = "$DEST" ] && { echo "refusing: destination is the source" >&2; exit 1; }

# =============================================================================
# THE ALLOWLIST
#
# Each entry is  <find-root>|<find-expression>. Everything matched is copied,
# preserving its path. Everything else is left behind. Add entries only after
# deciding, per file, that the content is publishable — see §1 of the handoff.
# =============================================================================
ALLOW=(
  # ---- analysis code -------------------------------------------------------
  # Every script, imaging included. Audited 2026-08-18: no embedded data. The
  # only subject IDs are in usage examples and in comments recording a corrupt
  # transfer (sub-011) and a participant's questionnaire missingness (sub-014);
  # no clinical VALUE is attached to any ID. code/archive/ is superseded work
  # and is deliberately not published.
  "code|-maxdepth 1 -type f \( -name '*.R' -o -name '*.sh' -o -name '*.py' \)"

  # ---- data that makes the behavioural analyses reproducible ---------------
  # BehavioralProcessed.csv: trial-level task ratings, RT and accuracy for 56
  # participants. Task-evoked state measures only — no trait clinical scores,
  # no demographics, no free text.
  # motionQC.csv: derived per-subject motion summaries. Also the public source
  # of the analysis sample (its 56 subids match, in order,
  # group/A/H1_SuiVsNeu/design.keep), which is why code/analysis_sample.R can
  # fall back to it without disclosing anything new.
  "repo/Data|-maxdepth 1 -type f \( -name 'BehavioralProcessed.csv' -o -name 'motionQC.csv' \)"

  # ---- manuscript-facing documents only ------------------------------------
  # The internal drafts, plans and review notes under repo/Docs are NOT here:
  # Outstanding_Information.md, Methods_draft.md, Results_draft.md,
  # Confound_Correction_Rerun.md, Pending_revisions_reliability.md,
  # H4H5_connectivity_plan.md, LEiDA_plan.md, Manuscript_Methods.md,
  # Methods_and_Results.md, MindLock_Main_Text.md and repo/Docs/archive/.
  #
  # 2026-09-25: NONE, by the user's decision — code and results only until the
  # paper is published. Add MindLock_MP.md, MindLock_Supplementary.md and
  # References_MP.md back here on acceptance. Preregistration_Deviations.md is
  # superseded by Supplement S16 and should not return on its own.

  # ---- rendered figures ----------------------------------------------------
  # Top level only. figures/figdata/ holds thresholded maps, ROI masks and
  # PER-SUBJECT extracts and is excluded by depth; figures/archive/ likewise.
  "figures|-maxdepth 1 -type f \( -name '*.png' -o -name '*.pdf' -o -name 'README.md' \)"

  # ---- aggregate results ---------------------------------------------------
  # Screened 2026-08-18: of 55 tracked group/*.txt, exactly two contain
  # per-subject rows — group/{A,B}/H1_imagery_action/subjects_used.txt, which
  # list the 46 participants entering the imagery-content analysis and are
  # therefore excluded below. One further file names sub-015 only as a
  # reference-grid FILENAME, with no value attached.
  #
  # Re-screened 2026-09-25 (88 files), this time also for per-subject values
  # laid out ACROSS a line rather than down it. Four files are exactly that:
  # group/{A,B}/H1_{global_control,tissue_nuisance}/{global,tissue}_cope1.txt,
  # one line of 56 per-participant cope means in design.keep order, i.e. a
  # per-subject imaging derivative. The Aug 18 row-based screen missed the A
  # pair. Excluded here; deny_scan now fails on the layout itself.
  #
  # Dated directories (<name>_YYYYMMDD: the N = 55 archives of 2026-09-04, the
  # pre-winsorising composites, the July strict-mask variants) hold superseded
  # results. They are group-level and safe, but a reader checking the paper's
  # numbers against them would find the wrong ones, so they are not published.
  "group|-type f -name '*.txt' ! -name 'subjects_used.txt' ! -name 'global_cope1.txt' ! -name 'tissue_cope1.txt' ! -path '*_20[0-9][0-9][0-9][0-9][0-9][0-9]/*'"

  # behav_covariates.csv is derived from BehavioralProcessed.csv alone and is
  # the committed reference output that --stage behavioural diffs against.
  # No other group/*.csv is published: the rest are per-subject imaging
  # derivatives (connectivity_long, task_occupancy, H4xH2_subject_level, ...).
  "group|-maxdepth 1 -type f -name 'behav_covariates.csv'"
)

# =============================================================================
# THE DENIAL SCAN — belt and braces. The allowlist is the control; this is the
# check that the control worked. Any hit is fatal.
# =============================================================================
deny_scan() {
  local root="$1" bad=0

  # Design-matrix family. NOTE design.keep.all: the pattern 'design.keep' does
  # not match it, which is exactly how a denylist would have let 11 subject-ID
  # lists through.
  local hits
  hits=$(find "$root" -name 'design.mat' -o -name 'design.con' -o -name 'design.grp' \
              -o -name 'design.keep*' 2>/dev/null | head -20)
  [ -n "$hits" ] && { echo "FATAL: design-matrix files present:"; echo "$hits"; bad=1; }

  # FSL design matrices identify themselves by their header.
  hits=$(grep -rlE '^/NumPoints' "$root" --exclude-dir=.git --exclude='sync_public.sh' 2>/dev/null | head -20)
  [ -n "$hits" ] && { echo "FATAL: files with an FSL /NumPoints header:"; echo "$hits"; bad=1; }

  # Imaging volumes and questionnaire workbooks.
  hits=$(find "$root" \( -name '*.nii' -o -name '*.nii.gz' -o -name '*.img' -o -name '*.hdr' \
              -o -name '*.xlsx' -o -name '*.rds' -o -name '*.npy' -o -name '*.tsv' \) 2>/dev/null | head -20)
  [ -n "$hits" ] && { echo "FATAL: imaging volumes or workbooks present:"; echo "$hits"; bad=1; }

  # The named controlled-access files, by name, wherever they landed.
  hits=$(find "$root" \( -name 'scalesWithComposite.csv' -o -name 'imagery_ratings.csv' \
              -o -name 'profileScore*.csv' -o -name 'subjects_used.txt' \) 2>/dev/null | head -20)
  [ -n "$hits" ] && { echo "FATAL: controlled-access file present:"; echo "$hits"; bad=1; }

  # Per-subject vectors written across one line (fslstats/fslmeants output): 30
  # or more numbers on one line of a .txt. No aggregate result here is that
  # wide; a sample-length vector is. The two published per-subject tables are
  # CSVs by design (see ADVISORY below), so only .txt is checked.
  hits=$(find "$root" -type f -name '*.txt' -exec \
              grep -lE '^[[:space:]]*([-+0-9.eE]+[[:space:],]+){29,}[-+0-9.eE]+' {} + 2>/dev/null | head -20)
  [ -n "$hits" ] && { echo "FATAL: per-subject value vectors (30+ numbers on one line):"; echo "$hits"; bad=1; }

  # Direct-identifier column names, as they appear in baseline_combined.xlsx.
  #
  # SCOPED TO DATA FILES ON PURPOSE. These names appear legitimately in prose and
  # in code comments — code/table1_participants.R carries a PRIVACY block naming
  # every one of them precisely so a reader knows not to publish the workbook, and
  # this script names them just below. A field name in a comment is documentation;
  # a field name in a CSV header is data. Only the latter is a finding.
  hits=$(find "$root" -type f \( -name '*.csv' -o -name '*.tsv' -o -name '*.txt' \
              -o -name '*.json' -o -name '*.xlsx' \) -exec \
              grep -lniE 'date_of_birth|mobile_number|gp_contact|gp_name|contact_name' {} + 2>/dev/null | head -20)
  [ -n "$hits" ] && { echo "FATAL: direct-identifier field names in a DATA file:"; echo "$hits"; bad=1; }

  # Subject IDs with a numeric value on the same line. ADVISORY, not fatal:
  # legitimate code builds "sub-%03d", legitimate prose names a subject in a
  # comment, and BehavioralProcessed.csv and motionQC.csv are per-subject tables BY
  # DESIGN — they are the published behavioural and QC data, deliberately classified
  # safe in the handoff audit, and are excluded here so they do not drown the signal.
  # Read every remaining hit; the test is whether a VALUE is bound to an ID.
  echo
  echo "ADVISORY — lines binding a subject ID to a number (read each one):"
  local adv
  adv=$(grep -rnE 'sub-[0-9]{3}' "$root" --exclude-dir=.git \
          --exclude='BehavioralProcessed.csv' --exclude='motionQC.csv' \
          --exclude='sync_public.sh' 2>/dev/null \
        | grep -E '[0-9]+\.[0-9]+' | head -20)
  if [ -n "$adv" ]; then printf '%s\n' "$adv" | sed 's/^/   /'; else echo "   (none)"; fi
  return $bad
}

# =============================================================================
if [ "$DRY" = 1 ]; then
  echo "DRY RUN — files that would be copied to $DEST"
  n=0
  for entry in "${ALLOW[@]}"; do
    root="${entry%%|*}"; expr="${entry#*|}"
    [ -d "$SRC/$root" ] || { echo "   (allowlist root absent: $root)"; continue; }
    c=$(cd "$SRC" && eval "find '$root' $expr" | wc -l)
    printf '   %-5s %s\n' "$c" "$root  [$expr]"
    n=$((n+c))
  done
  echo "   ----- $n files total"
  exit 0
fi

echo "== syncing public snapshot"
echo "   from: $SRC"
echo "   to:   $DEST"
mkdir -p "$DEST"

# Clear previously synced content, never the destination's own git history or
# the files that live only in the public repo (README, LICENSE, .gitignore).
for d in code repo figures group; do rm -rf "${DEST:?}/$d"; done

total=0
for entry in "${ALLOW[@]}"; do
  root="${entry%%|*}"; expr="${entry#*|}"
  [ -d "$SRC/$root" ] || { echo "   WARN allowlist root absent: $root" >&2; continue; }
  while IFS= read -r f; do
    mkdir -p "$DEST/$(dirname "$f")"
    cp -p "$SRC/$f" "$DEST/$f"
    total=$((total+1))
  done < <(cd "$SRC" && eval "find '$root' $expr")
done
echo "   copied $total files"

# The public repo's own top-level files. Until 2026-09-25 these existed only in
# the destination, so the only copy lived on one machine; public/ keeps them
# versioned here. Copied last so they always reflect the private source.
for f in README.md .gitignore LICENSE LICENSE-docs; do
  [ -f "$SRC/public/$f" ] && cp -p "$SRC/public/$f" "$DEST/$f"
done
echo "   top-level: $(cd "$SRC/public" && ls -A | tr '\n' ' ')"

echo
echo "== verification"
if deny_scan "$DEST"; then
  echo
  echo "   PASS — no controlled-access content found in $DEST"
else
  echo
  echo "   *** FAILED — do not push. Fix the allowlist above and re-run. ***"
  exit 1
fi

# Readiness, not privacy: unresolved decisions in the public README. Not fatal,
# so a snapshot can still be built for review, but it must not be pushed yet.
todo=$(grep -noE '\[(VERIFY BEFORE PUBLISHING|CONTACT TO CONFIRM|LICENCE TO DECIDE)[^]]*' "$DEST/README.md" 2>/dev/null)
[ -f "$DEST/LICENSE" ] || todo="${todo:+$todo$'\n'}(no LICENSE file)"
if [ -n "$todo" ]; then
  echo
  echo "   NOT READY TO PUSH — open items:"
  printf '%s\n' "$todo" | cut -c1-110 | sed 's/^/     /'
fi

echo
echo "Next: inspect $DEST, then create the public repository and push by hand."
echo "      git -C '$DEST' init && git -C '$DEST' add -A && git -C '$DEST' commit"
