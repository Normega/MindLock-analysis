#!/usr/bin/env python
"""extract_network_ts.py — denoised CAREN network time series for H4/H5 (and LEiDA later).

Per subject x task run:
  1. load the fMRIPrep preproc BOLD  (FEAT's filtered_func_data was trimmed away by the
     first-level batch, so connectivity time series are rebuilt from source)
  2. restrict to the union of the network masks (saves memory; nothing else needs loading)
  3. detrend, band-pass, and regress out the SAME 20 confounds used in the GLM
     -- confounds are filtered with the identical filter before regression, so the
     regression cannot reintroduce frequencies the filter removed (Lindquist et al. 2019)
  4. per network mask, take the MEDIAN across voxels at each TR (pre-registered), and the
     MEAN as the pre-declared sensitivity analysis

Band is a parameter: H4/H5 use 0.01-0.1 Hz; the LEiDA extension will re-run this with
0.04-0.07 Hz (narrower, so that ~100 s components cannot leak across our ~51 s blocks).

Output: group/connectivity/network_ts/<band>/<sub>_<run>.tsv
        columns  <NET>_med / <NET>_mean  for NET in SAL ECN SMN DMN VIS DMN_pfc ECN_pfc

Usage:
  fslpython code/extract_network_ts.py [--band 0.01 0.1] [--nproc 6] [--sub sub-001] [--force]
"""
import argparse, os, sys, glob, re
import numpy as np, nibabel as nib
from scipy.signal import butter, filtfilt, detrend

ROOT = os.environ.get("MINDLOCK_ROOT", "/media/normega/BigStore/Mindlock")
MASKDIR = f"{ROOT}/group/connectivity/masks"
NETS = ["SAL", "ECN", "SMN", "DMN", "VIS", "DMN_pfc", "ECN_pfc"]
TR = 0.8


PARCEL_IMG = None      # set by --parcels; switches to per-parcel output (LEiDA)


def load_masks():
    """Coverage-masked networks (network AND group mask) — there is no signal to take a
    median over outside the functional coverage.

    With --parcels, returns one mask per label of a labelled parcellation instead of the
    5+2 CAREN networks. Same downstream code path: each entry becomes a column pair
    (median, mean) in the output tsv."""
    if PARCEL_IMG:
        lab = nib.load(PARCEL_IMG).get_fdata()
        ids = sorted(int(v) for v in np.unique(lab) if v > 0)
        return {f"P{i:03d}": (lab == i) for i in ids}
    ms = {}
    for n in NETS:
        p = f"{MASKDIR}/net_{n}_cov.nii.gz"
        if not os.path.exists(p):
            sys.exit(f"missing mask {p} — run code/caren_networks.sh first")
        ms[n] = nib.load(p).get_fdata() > 0.5
    return ms


def find_runs(sub_filter=None, task="IMAGEN", confdir=None):
    """task defaults to the IMAGEN task runs (H4/H5). Pass task='rest' + the
    matching confdir for the E2 resting-state pass; runs with no confound file
    are simply not emitted, so E2 runs complete-case."""
    confdir = confdir or f"{ROOT}/FSL/confounds"
    pat = f"{ROOT}/fmriprep/*/ses-*/func/*task-{task}_run-*_space-MNI152NLin2009cAsym_desc-preproc_bold.nii.gz"
    out = []
    for f in sorted(glob.glob(pat)):
        b = os.path.basename(f)
        sub = b.split("_")[0]
        run = re.search(r"_run-0*(\d+)_", b).group(1)
        if sub_filter and sub != sub_filter:
            continue
        conf = f"{confdir}/{sub}/{sub}_run-{run}_confounds.txt"
        out.append((sub, f"run-{run}", f, conf))
    return out


def process(job):
    sub, run, bold, conf, lo, hi, outdir, force = job
    out = f"{outdir}/{sub}_{run}.tsv"
    if os.path.exists(out) and not force:
        return f"SKIP {sub} {run}"
    if not os.path.exists(conf):
        return f"FAIL {sub} {run}: no confounds file"

    masks = load_masks()
    union = np.zeros(next(iter(masks.values())).shape, bool)
    for m in masks.values():
        union |= m

    img = nib.load(bold)
    if img.shape[:3] != union.shape:
        return f"FAIL {sub} {run}: grid {img.shape[:3]} != mask {union.shape}"
    Y = img.get_fdata(dtype=np.float32)[union].T.astype(np.float64)   # (T, V)
    del img
    T = Y.shape[0]

    X = np.loadtxt(conf)
    if X.ndim == 1:
        X = X[:, None]
    if X.shape[0] != T:
        return f"FAIL {sub} {run}: confounds {X.shape[0]} rows vs {T} volumes"

    # drop voxels with no signal (edge of coverage, dropout)
    good = np.isfinite(Y).all(0) & (Y.std(0) > 0)
    Y = Y[:, good]
    if Y.shape[1] == 0:
        return f"FAIL {sub} {run}: no valid voxels"

    # 1) linear detrend (also removes the mean)
    Y = detrend(Y, axis=0, type="linear")
    X = detrend(X, axis=0, type="linear")

    # 2) band-pass BOTH data and confounds with the identical filter
    b, a = butter(2, [lo / (0.5 / TR), hi / (0.5 / TR)], btype="band")
    Y = filtfilt(b, a, Y, axis=0)
    X = filtfilt(b, a, X, axis=0)

    # 3) regress the filtered confounds out of the filtered data
    D = np.c_[np.ones(T), X]
    beta, *_ = np.linalg.lstsq(D, Y, rcond=None)
    R = Y - D @ beta

    # 4) network summaries — median (registered) and mean (sensitivity)
    sub_masks = {n: m[union][good] for n, m in masks.items()}
    cols, names = [], []
    for n in masks:          # NETS in network mode; P001..Pnnn in --parcels mode
        sel = sub_masks[n]
        if sel.sum() == 0:
            return f"FAIL {sub} {run}: empty mask {n}"
        cols.append(np.median(R[:, sel], axis=1)); names.append(f"{n}_med")
        cols.append(R[:, sel].mean(axis=1));       names.append(f"{n}_mean")
    M = np.column_stack(cols)

    os.makedirs(outdir, exist_ok=True)
    np.savetxt(out, M, fmt="%.6e", delimiter="\t", header="\t".join(names), comments="")
    return f"OK   {sub} {run}  T={T}  V={int(good.sum())}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--band", nargs=2, type=float, default=[0.01, 0.10],
                    help="band-pass in Hz (H4/H5: 0.01 0.10; LEiDA: 0.04 0.07)")
    ap.add_argument("--nproc", type=int, default=6)
    ap.add_argument("--sub", default=None)
    ap.add_argument("--force", action="store_true")
    # E2 resting-state pass: --task rest --confdir FSL/confounds_rest --outroot .../network_ts_rest
    ap.add_argument("--task", default="IMAGEN", help="fMRIPrep task label (default IMAGEN; 'rest' for E2)")
    ap.add_argument("--confdir", default=None, help="confound dir (default FSL/confounds)")
    ap.add_argument("--outroot", default=None, help="output root (default group/connectivity/network_ts)")
    # HAZARD: --parcels changes WHAT is extracted but NOT where it goes. Without a matching
    # --outroot it writes 90-parcel files into the 7-network directory, and with --force it
    # would overwrite the network timeseries every published H4/H5 result depends on. Always
    # pass --outroot with --parcels.
    ap.add_argument("--parcels", default=None,
                    help="labelled parcellation image (e.g. Atlas/aal90/aal90_cov.nii.gz). "
                         "Switches from the 5+2 CAREN networks to one column pair per label, "
                         "for LEiDA. Overrides --maskdir.")
    ap.add_argument("--maskdir", default=None,
                    help="network mask dir (default group/connectivity/masks). E2 needs "
                         "masks_rest: the rest runs are on a different grid than the task runs.")
    a = ap.parse_args()

    if a.maskdir:                      # set before Pool() so forked workers inherit it
        global MASKDIR
        MASKDIR = a.maskdir
    if a.parcels:
        global PARCEL_IMG
        PARCEL_IMG = a.parcels
        if not os.path.exists(PARCEL_IMG):
            sys.exit(f"missing parcellation {PARCEL_IMG} — run code/aal90_parcels.sh first")

    lo, hi = a.band
    tag = f"bp{lo:g}-{hi:g}"
    outroot = a.outroot or f"{ROOT}/group/connectivity/network_ts"
    outdir = f"{outroot}/{tag}"
    os.makedirs(outdir, exist_ok=True)

    runs = find_runs(a.sub, task=a.task, confdir=a.confdir)
    print(f"{len(runs)} task-{a.task} runs -> {outdir}  (band {lo}-{hi} Hz, TR={TR})", flush=True)
    jobs = [(s, r, b, c, lo, hi, outdir, a.force) for s, r, b, c in runs]

    if a.nproc > 1:
        from multiprocessing import Pool
        with Pool(a.nproc) as p:
            res = []
            for i, m in enumerate(p.imap_unordered(process, jobs), 1):
                res.append(m)
                if m.startswith("FAIL") or i % 25 == 0:
                    print(f"[{i}/{len(jobs)}] {m}", flush=True)
    else:
        res = [process(j) for j in jobs]

    ok = sum(r.startswith("OK") for r in res)
    sk = sum(r.startswith("SKIP") for r in res)
    fails = [r for r in res if r.startswith("FAIL")]
    print(f"\ndone: {ok} OK, {sk} skipped, {len(fails)} FAIL")
    for f in fails:
        print("  " + f)


if __name__ == "__main__":
    main()
