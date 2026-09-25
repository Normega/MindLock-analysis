#!/usr/bin/env bash
# group_analysis.sh <A|B> [NPERM]
# Group inference for MindLock, per the OSF pre-reg (xctf6). Runs on the
# within-subject fixed-effects copes (see within_subject_fe.sh). Data are already
# in a common MNI152NLin2009cAsym grid, so copes merge directly — no resampling.
#
# PRIMARY correction: TFCE via randomise permutation, pcorr<.05.
# ALTERNATIVE (registered): cluster correction at FDR<.05, voxel-forming p<.001
#   -> produced by group_fdr_alt.sh from the randomise voxelwise p-maps.
#
# Tests (cope indices per make_firstlevel_fsf.py; identical layout A & B for 1-4):
#   H1  one-sample TFCE on cope1  (Suicide vs Neutral,        [SuiD+SuiA]-[NeuD+NeuA])
#   H2  one-sample TFCE on cope2  (Dec-vs-Anal reactivity interaction)
#   H3  cope2 with each covariate SEPARATELY (ffmq, rrs, risk): covariate-slope = moderation
#       follow-up simple effects: same covariate design on cope3 (Dec) & cope4 (Anal)
#
# Outputs: $MINDLOCK_ROOT/group/<variant>/<test>/  with randomise _tfce_corrp_* maps.
set -uo pipefail
VARIANT="${1:?usage: group_analysis.sh <A|B> [NPERM]}"
NPERM="${2:-5000}"
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
. "$SCRIPTDIR/config.sh"

FEBASE="$RESROOT_BASE/$VARIANT"
# GROUPBASE is env-overridable so alternative first-level models write their group
# results elsewhere. Without it this resolves to group/ exactly as before — which
# matters, because writing model-B or model-C maps into group/A/ would silently
# overwrite the registered results.
GROUP="${GROUPBASE:-$MINDLOCK_ROOT/group}/$VARIANT"
mkdir -p "$GROUP"
BUILD="$SCRIPTDIR/build_group_design.py"

# The `risk` covariate is read from group/profileScore.csv — the reproducible port in
# code/profile_score.R — rather than from repo/Data/scalesWithComposite.csv. The two
# differ only in how the depressive-episode count is handled: the distributed 2025 column
# discards the ten "too many to individuate" answers (coded 40/99) as missing, whereas the
# port winsorises them to the highest countable answer in the sample (12), which is what
# those codes actually mean. The composites correlate r = +0.993. scalesWithComposite.csv
# is deliberately left untouched so the distributed file still matches the numbers quoted
# in the pre-registration. RISK_CSV=<path> overrides this for sensitivity runs.
RISK_CSV="${RISK_CSV:-$MINDLOCK_ROOT/group/profileScore.csv}"

# subjects with a within-subject FE cope1 present
mapfile -t SUBS < <(for d in "$FEBASE"/sub-*; do s=$(basename "$d"); \
  [ -f "$d/fe/cope1.feat/cope1.nii.gz" ] && echo "$s"; done | sort)
echo "variant $VARIANT: ${#SUBS[@]} subjects with FE copes"
[ "${#SUBS[@]}" -lt 2 ] && { echo "too few subjects — is within_subject_fe done?"; exit 1; }

# helper: merge a given cope index across a subject list (row order preserved) -> 4D
merge_cope() { # <cope_idx> <out4d> <sub...>
  local ci="$1" out="$2"; shift 2
  local files=(); for s in "$@"; do files+=("$FEBASE/$s/fe/cope${ci}.feat/cope1.nii.gz"); done
  fslmerge -t "$out" "${files[@]}"
}

# group mask = voxels present (nonzero) in EVERY subject's FE mask, intersected
build_group_mask() { # <out> <sub...>
  local out="$1"; shift
  cp "$FEBASE/$1/fe/mask.nii.gz" "$out"
  for s in "$@"; do fslmaths "$out" -mul "$FEBASE/$s/fe/mask.nii.gz" "$out"; done
  fslmaths "$out" -bin "$out"
}

GMASK="$GROUP/group_mask.nii.gz"
build_group_mask "$GMASK" "${SUBS[@]}"
echo "group mask voxels: $(fslstats "$GMASK" -V | awk '{print $1}')"

run_onesample() { # <test> <cope_idx>  — TWO-TAILED: pass the 2-contrast design (pos/neg)
  local test="$1" ci="$2" d="$GROUP/$1"; mkdir -p "$d"
  [ -f "$d/${test}_tfce_corrp_tstat2.nii.gz" ] && { echo "[$test] SKIP (already two-tailed)"; return; }
  python3 "$BUILD" --mode onesample --subjects "${SUBS[@]}" --out "$d/design" >/dev/null
  merge_cope "$ci" "$d/cope4d.nii.gz" "${SUBS[@]}"
  echo "[$test] randomise one-sample cope$ci, N=${#SUBS[@]}, $NPERM perms (TFCE, 2-tailed)"
  # -d/-t (not -1): randomise auto-detects the one-sample all-ones design and sign-flips,
  # producing tstat1 (contrast +1) AND tstat2 (contrast -1) = both tails in one run.
  randomise -i "$d/cope4d.nii.gz" -o "$d/$test" -d "$d/design.mat" -t "$d/design.con" \
            -m "$GMASK" -T -n "$NPERM" -x --uncorrp
}

run_covariate() { # <test> <cope_idx> <cov>  — already two-tailed (design.con has cov_pos & cov_neg)
  local test="$1" ci="$2" cov="$3" d="$GROUP/$1"; mkdir -p "$d"
  [ -f "$d/${test}_tfce_corrp_tstat2.nii.gz" ] && { echo "[$test] SKIP (already two-tailed)"; return; }
  local csvarg=(); [ "$cov" = risk ] && csvarg=(--csv "$RISK_CSV")
  mapfile -t KEEP < <(python3 "$BUILD" --mode covariate --covariate "$cov" \
                        "${csvarg[@]}" --subjects "${SUBS[@]}" --out "$d/design")
  local kept=(${KEEP[0]})
  merge_cope "$ci" "$d/cope4d.nii.gz" "${kept[@]}"
  echo "[$test] randomise covariate=$cov cope$ci, N=${#kept[@]}, $NPERM perms (TFCE)"
  randomise -i "$d/cope4d.nii.gz" -o "$d/$test" -d "$d/design.mat" -t "$d/design.con" \
            -m "$GMASK" -T -n "$NPERM" -x --uncorrp -D
}

# ---- PRIMARY confirmatory tests ----
run_onesample H1_SuiVsNeu    1
run_onesample H2_DecVsAnal   2

for cov in ffmq rrs risk; do
  run_covariate "H3_${cov}_interaction" 2 "$cov"     # moderation of Dec-Anal interaction
  run_covariate "H3_${cov}_simple_Dec"  3 "$cov"     # follow-up simple effect (Decentered)
  run_covariate "H3_${cov}_simple_Anal" 4 "$cov"     # follow-up simple effect (Analytic)
done

# ---- EXPLORATORY simple-effects decomposition (NOT pre-registered confirmatory) ----
# Unpacks the H2 interaction and reports each cell of the 2x2. One-sample group maps.
# Cope indices (identical 2x2 layout for A & B; A=Maintenance phase, B=combined block):
#   3=Suicide-vs-Neutral within Decentered, 4=within Analytic; 5-8 = the four cell betas.
if [ "${SKIP_EXPLORATORY:-0}" != 1 ]; then
  run_onesample SE_reactivity_Dec       3   # Suicide-Neutral within Decentered  (simple effect)
  run_onesample SE_reactivity_Anal      4   # Suicide-Neutral within Analytic    (simple effect)
  run_onesample Cell_Dec_Neutral        5   # beta: Decentered x Neutral
  run_onesample Cell_Dec_Suicide        6   # beta: Decentered x Suicide
  run_onesample Cell_Anal_Neutral       7   # beta: Analytic  x Neutral
  run_onesample Cell_Anal_Suicide       8   # beta: Analytic  x Suicide
fi

echo "GROUP DONE variant $VARIANT — TFCE corrp maps in $GROUP/*/"
