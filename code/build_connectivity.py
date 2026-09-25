#!/usr/bin/env python
"""build_connectivity.py — block segmentation and between-network correlations for H4/H5.

For each subject, cuts the denoised network time series into imagery blocks, concatenates
them within condition, and computes the three pre-registered between-network correlations:

    H4   DMN_pfc : ECN_pfc     (prefrontal DMN-ECN, 'dorsal nexus')
    H5a  SMN     : SAL
    H5b  VIS     : SAL

Design decisions locked with the PI (2026-07-26):
  * window  : Maintenance only = PRIMARY (consistent with the Variant A primary for H1-H3);
              Gen+Maint = pre-declared sensitivity
  * signal  : MEDIAN across voxels = registered; MEAN = pre-declared sensitivity
  * grouping: by Mode (Decentered vs Analytic) = CONFIRMATORY, collapsing content, as registered;
              by Mode x Content = clearly-labelled EXPLORATORY (the connectivity analogue of H2)

Every combination is written to one long CSV; the R script selects the confirmatory rows.

Blocks are demeaned INDIVIDUALLY before concatenation, so that block-to-block mean offsets
cannot inflate the correlation. Windows are shifted +HRF_SHIFT s for haemodynamic lag; the
block end is left unshifted, which is conservative (it drops the tail of the response rather
than risking bleed from the following rating period).

Output: group/connectivity/connectivity_long.csv
Usage:  fslpython code/build_connectivity.py [--band 0.01 0.1] [--shift 5.0]
"""
import argparse, os, glob, csv, re
import numpy as np

ROOT = os.environ.get("MINDLOCK_ROOT", "/media/normega/BigStore/Mindlock")
TR = 0.8
MODE = {"Sense": "Decentered", "Judge": "Analytic"}
CONTENT = {"N": "Neutral", "S": "Suicide"}
PAIRS = [("H4", "DMN_pfc", "ECN_pfc"), ("H5a", "SMN", "SAL"), ("H5b", "VIS", "SAL")]
MIN_TR = 20          # a usable block
MIN_TOTAL = 100      # a usable subject x condition series


def read_ev(path):
    """3-column FSL EV -> [(onset, duration)]; skips the '0 0 0' null events."""
    out = []
    if not os.path.exists(path):
        return out
    for line in open(path):
        p = line.split()
        if len(p) >= 2:
            on, dur = float(p[0]), float(p[1])
            if dur > 0:
                out.append((on, dur))
    return out


def segments(ts, blocks, shift, n_tr):
    """Cut, demean and concatenate block segments."""
    segs = []
    for on, dur in blocks:
        a = int(np.ceil((on + shift) / TR))
        b = int(np.floor((on + dur) / TR))
        a, b = max(a, 0), min(b, n_tr)
        if b - a >= MIN_TR:
            s = ts[a:b]
            segs.append(s - s.mean(0))
    return segs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--band", nargs=2, type=float, default=[0.01, 0.10])
    ap.add_argument("--shift", type=float, default=5.0, help="HRF lag in seconds")
    # --per-run pools WITHIN each run instead of across a subject's four runs, adding a
    # `run` column and writing to connectivity_per_run.csv. Needed to put a test-retest
    # reliability on the coupling measure: the default output concatenates all four
    # blocks into ONE correlation per cell, so it carries no run-to-run variance and no
    # ICC can be computed from it. Nothing else changes — same segmentation, same
    # demeaning, same QC thresholds — and the default path never touches the new file,
    # so connectivity_long.csv and every result built on it are unaffected.
    ap.add_argument("--per-run", action="store_true",
                    help="emit one row per run (reliability); writes connectivity_per_run.csv")
    # --halves pools runs 1+3 against runs 2+4, so each half is a CONCATENATED estimate
    # over ~2x the data of a single run. This matters: --per-run reliability is the
    # reliability of an AVERAGE of four noisy per-run correlations, whereas the published
    # covariate is a single correlation over all four runs concatenated. Concatenating is
    # the more precise construction, so if a measure looks unreliable under --per-run the
    # obvious objection is that per-run series are simply too short. --halves removes that
    # objection by splitting on the same construction the published measure uses.
    ap.add_argument("--halves", action="store_true",
                    help="pool runs 1+3 vs 2+4; writes connectivity_halves.csv")
    a = ap.parse_args()
    tag = f"bp{a.band[0]:g}-{a.band[1]:g}"
    tsdir = f"{ROOT}/group/connectivity/network_ts/{tag}"
    if a.per_run and a.halves:
        ap.error("--per-run and --halves are mutually exclusive")
    split = a.per_run or a.halves
    out = (f"{ROOT}/group/connectivity/connectivity_per_run.csv" if a.per_run else
           f"{ROOT}/group/connectivity/connectivity_halves.csv" if a.halves else
           f"{ROOT}/group/connectivity/connectivity_long.csv")

    def grp(run):
        """Grouping label for a run, or None when pooling across all runs."""
        if a.per_run:
            return run
        if a.halves:
            return "half-A" if int(run.split("-")[1]) % 2 else "half-B"
        return None

    subs = sorted({os.path.basename(f).split("_")[0] for f in glob.glob(f"{tsdir}/sub-*_run-*.tsv")})
    print(f"{len(subs)} subjects with network time series in {tsdir}")

    rows, qc = [], []
    for sub in subs:
        # gather per-condition segments across this subject's runs
        # key: (window, signal, mode, content) -> list of demeaned segments
        pool = {}
        for f in sorted(glob.glob(f"{tsdir}/{sub}_run-*.tsv")):
            run = re.search(r"_(run-\d+)\.tsv", f).group(1)
            names = open(f).readline().strip().split("\t")
            X = np.loadtxt(f, skiprows=1)
            n_tr = X.shape[0]
            idx = {n: i for i, n in enumerate(names)}
            for window, evtag in (("maint", "Maint"), ("genmaint", "GenMaint")):
                for mkey, mode in MODE.items():
                    for ckey, content in CONTENT.items():
                        ev = f"{ROOT}/FSL/evs/{sub}/{sub}_{run}_{evtag}_{mkey}_{ckey}.txt"
                        blocks = read_ev(ev)
                        if not blocks:
                            continue
                        for signal in ("med", "mean"):
                            cols = [idx[f"{n}_{signal}"] for n in
                                    ("SAL", "ECN", "SMN", "DMN", "VIS", "DMN_pfc", "ECN_pfc")]
                            sub_ts = X[:, cols]
                            segs = segments(sub_ts, blocks, a.shift, n_tr)
                            if segs:
                                g = grp(run)
                                key = ((g, window, signal, mode, content) if split
                                       else (window, signal, mode, content))
                                pool.setdefault(key, []).extend(segs)

        netidx = {n: i for i, n in enumerate(
            ("SAL", "ECN", "SMN", "DMN", "VIS", "DMN_pfc", "ECN_pfc"))}

        def emit(window, signal, mode, content, segs, run=None):
            if not segs:
                return
            M = np.vstack(segs)
            n = M.shape[0]
            if n < MIN_TOTAL:
                qc.append(f"{sub} {run or ''} {window}/{signal}/{mode}/{content}: "
                          f"only {n} TRs — dropped")
                return
            for hyp, n1, n2 in PAIRS:
                r = float(np.corrcoef(M[:, netidx[n1]], M[:, netidx[n2]])[0, 1])
                r = min(max(r, -0.999999), 0.999999)
                row = dict(subject=sub, hypothesis=hyp, pair=f"{n1}:{n2}",
                           window=window, signal=signal, mode=mode, content=content,
                           n_blocks=len(segs), n_tr=n, r=round(r, 6),
                           z=round(float(np.arctanh(r)), 6))
                if run is not None:
                    row = dict(subject=sub, run=run, **{k: v for k, v in row.items()
                                                        if k != "subject"})
                rows.append(row)

        runs = sorted({k[0] for k in pool}) if split else [None]
        for run in runs:
            for window in ("maint", "genmaint"):
                for signal in ("med", "mean"):
                    for mode in MODE.values():
                        # CONFIRMATORY: collapse content within mode
                        both = []
                        for content in CONTENT.values():
                            key = ((run, window, signal, mode, content) if split
                                   else (window, signal, mode, content))
                            s = pool.get(key, [])
                            both += s
                            # EXPLORATORY: mode x content
                            emit(window, signal, mode, content, s, run)
                        emit(window, signal, mode, "all", both, run)

    os.makedirs(os.path.dirname(out), exist_ok=True)
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    conf = [r for r in rows if r["window"] == "maint" and r["signal"] == "med" and r["content"] == "all"]
    print(f"\n{len(rows)} rows -> {out}")
    print(f"confirmatory cells (maint/median/collapsed): {len(conf)} "
          f"= {len(conf)//6} subjects x 3 pairs x 2 modes")
    for hyp, n1, n2 in PAIRS:
        sel = [r for r in conf if r["hypothesis"] == hyp]
        for mode in MODE.values():
            v = [r["z"] for r in sel if r["mode"] == mode]
            tr = [r["n_tr"] for r in sel if r["mode"] == mode]
            print(f"  {hyp} {n1}:{n2:8s} {mode:11s} n={len(v):2d}  "
                  f"mean z={np.mean(v):+.3f} (sd {np.std(v, ddof=1):.3f})  median TRs={int(np.median(tr))}")
    if qc:
        print(f"\n{len(qc)} dropped cells:")
        for q in qc[:20]:
            print("  " + q)


if __name__ == "__main__":
    main()
