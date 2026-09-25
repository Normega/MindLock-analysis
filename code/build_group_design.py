#!/usr/bin/env python3
"""
build_group_design.py — emit FSL group-level design.mat/con/grp for MindLock.

Two modes:
  --mode onesample --subjects sub-001 sub-003 ...
      One-sample group mean (H1, H2). design = single column of 1s, contrast [1] & [-1].

  --mode covariate --covariate {ffmq|rrs|risk} --subjects sub-001 ...
      H3 moderation: design = [intercept, z(covariate)]; the covariate slope contrast
      [0 1] (and [0 -1]) tests whether the trait moderates the subject-level interaction
      map (Dec-Anal reactivity), per pre-reg (covariates entered SEPARATELY, z-scored).

Covariate operationalisation (locked, from pre-reg + handoff):
  ffmq = ffmq_total                       (Dispositional Mindfulness)
  rrs  = RRS_brooding + RRS_reflection     (Dispositional Rumination = RRS-10 total, Treynor)
  risk = profileScore                      (Composite Suicide Risk, PCA component)

Subjects are matched to rows by subid (sub-0NN -> str(int(NN))). Subjects lacking a
covariate row are dropped (complete-case; pre-reg has no imputation rule). The emitted
KEEP file lists the retained subjects IN ROW ORDER — the caller MUST fslmerge the
subject copes in exactly this order.

Writes <out>.mat, <out>.con, <out>.grp, <out>.keep  (and prints kept subjects to stdout).
z-scoring uses the sample mean/SD of the RETAINED subjects (population SD, ddof=0),
matching FSL's --demean expectations for a mean-centred covariate.
"""
import argparse, csv, os, sys, statistics as st

CSV = os.path.join(os.path.dirname(__file__), "..", "repo", "Data", "scalesWithComposite.csv")

def subid(s):  # sub-001 -> '1'
    return str(int(s.split("-")[1]))

def cov_value(row, which):
    if which == "ffmq": return float(row["ffmq_total"])
    if which == "rrs":  return float(row["RRS_brooding"]) + float(row["RRS_reflection"])
    if which == "risk": return float(row["profileScore"])
    # E2 resting-state connectivity covariates — require --csv
    # group/connectivity/E2_rest_covariates.csv (built by code/E2_rest_covariates.R)
    if which == "e2_sal": return float(row["E2_SAL"])
    if which == "e2_dmn": return float(row["E2_DMN"])
    # BEHAVIOURAL reactivity covariates — require --csv group/behav_covariates.csv
    # (built by code/make_behav_covariates.R). State measures from the same trials as the
    # imaging, matched by mode to the brain contrast they are tested against: brain
    # reactivity within Analytic against behavioural reactivity within Analytic, and so on.
    if which in ("d_react_dec", "d_react_ana", "d_inter",
                 "v_react_dec", "v_react_ana", "v_inter"): return float(row[which])
    # FRAME covariates (Decentered - Analytic, collapsed over content). These are the
    # only behavioural measures matched to the FRAME main-effect contrast; the six above
    # are content differences and belong with the reactivity maps.
    if which in ("d_frame", "v_frame"): return float(row[which])
    # exploratory: per-subject H4 connectivity difference, z(Dec)-z(Ana)
    if which == "h4conn": return float(row["H4CONN"])
    # EXPLORATORY (not pre-registered): clinician rating of the action content of the
    # SUICIDAL imagery only. Requires --csv repo/Data/imagery_ratings.csv
    if which == "imagery": return float(row["imagery_rating"])
    raise ValueError(which)

# Contrast names. Default is the generic pos/neg pair used by every pre-registered
# covariate — do NOT rename those, the archived maps are labelled with them.
# `imagery` overrides them because its scale runs BACKWARDS relative to the construct
# (1 = most motor, 3 = most static), so "cov_pos" would read as the opposite of what
# it tests. Weights are unchanged; only the labels differ.
CON_NAMES = {
    "imagery": ("imagery_more_iconic", "imagery_more_motor"),
}

def main():
    p = argparse.ArgumentParser()
    p.add_argument("--mode", required=True, choices=["onesample", "covariate"])
    p.add_argument("--covariate", choices=["ffmq", "rrs", "risk", "e2_sal", "e2_dmn",
                                           "h4conn", "imagery",
                                           "d_react_dec", "d_react_ana", "d_inter",
                                           "v_react_dec", "v_react_ana", "v_inter",
                             "d_frame", "v_frame"])
    p.add_argument("--subjects", nargs="+", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--csv", default=CSV)
    a = p.parse_args()

    subs = list(dict.fromkeys(a.subjects))  # de-dup, keep order

    if a.mode == "onesample":
        kept = subs
        mat_rows = [[1.0] for _ in kept]
        con = [("group_mean_pos", [1.0]), ("group_mean_neg", [-1.0])]
        nwaves = 1
    else:
        if not a.covariate:
            sys.exit("covariate mode needs --covariate")
        rows = {r["subid"]: r for r in csv.DictReader(open(a.csv))}
        kept, vals = [], []
        for s in subs:
            r = rows.get(subid(s))
            if r is None:
                continue  # complete-case drop
            kept.append(s); vals.append(cov_value(r, a.covariate))
        mu = st.fmean(vals)
        sd = st.pstdev(vals)
        if sd == 0:
            sys.exit("covariate has zero variance")
        z = [(v - mu) / sd for v in vals]
        mat_rows = [[1.0, zi] for zi in z]   # intercept + z(covariate)
        pos, neg = CON_NAMES.get(a.covariate, ("cov_pos", "cov_neg"))
        con = [(pos, [0.0, 1.0]), (neg, [0.0, -1.0])]
        nwaves = 2

    npts = len(kept)
    # design.mat
    with open(a.out + ".mat", "w") as f:
        f.write(f"/NumWaves {nwaves}\n/NumPoints {npts}\n")
        # PPheights help FSL scale the design image; harmless if approximate
        f.write("/Matrix\n")
        for r in mat_rows:
            f.write(" ".join(f"{x:.6f}" for x in r) + "\n")
    # design.con
    with open(a.out + ".con", "w") as f:
        for i, (nm, _) in enumerate(con, 1):
            f.write(f"/ContrastName{i} {nm}\n")
        f.write(f"/NumWaves {nwaves}\n/NumContrasts {len(con)}\n/Matrix\n")
        for _, w in con:
            f.write(" ".join(f"{x:.6f}" for x in w) + "\n")
    # design.grp (single exchangeability group — unrelated subjects)
    with open(a.out + ".grp", "w") as f:
        f.write(f"/NumWaves 1\n/NumPoints {npts}\n/Matrix\n")
        for _ in kept:
            f.write("1\n")
    # keep list (row order) — caller merges copes in THIS order
    with open(a.out + ".keep", "w") as f:
        f.write("\n".join(kept) + "\n")

    print(f"kept {npts} subjects", file=sys.stderr)
    print(" ".join(kept))

if __name__ == "__main__":
    main()
