#!/usr/bin/env python
"""h4_gsr_test.py — does the H4 coupling increase survive proper global signal regression?

The supplement currently reports this test using a PROXY for global signal: the mean of the
five CAREN network timeseries. That was enough to reject the account, but a reviewer asking
about the low-activity/high-connectivity confound will reasonably want fMRIPrep's own
`global_signal`. This does that.

PREPROCESSING MUST MATCH, or the test is meaningless. extract_network_ts.py produced the
network timeseries by: linear detrend of data and confounds; band-pass of BOTH with an
identical 2nd-order Butterworth (filtfilt); then regression of the filtered 20 confounds out of
the filtered data. `global_signal` is put through exactly the same sequence here, including
residualising it against the same 20 confounds — otherwise it would still carry motion and
physiological variance that has already been removed from the networks, and partialling it out
would over-correct.

Blocks are segmented as in build_connectivity.py: +5 s haemodynamic shift, >= 20 TR.

Reports, per participant and mode, the DMN_pfc:ECN_pfc correlation raw and with global signal
partialled out, Fisher-z, then the paired mode effect.

Usage: fslpython code/h4_gsr_test.py
"""
import os, glob, re, sys
import numpy as np
from scipy.signal import butter, filtfilt, detrend

ROOT = os.environ.get("MINDLOCK_ROOT", "/media/normega/BigStore/Mindlock")
TR, LO, HI, SHIFT, MIN_TR = 0.8, 0.01, 0.10, 5.0, 20
TSD = f"{ROOT}/group/connectivity/network_ts/bp{LO:g}-{HI:g}"

def read_ev(p):
    if not os.path.exists(p): return []
    out = []
    for line in open(p):
        q = line.split()
        if len(q) >= 2 and float(q[1]) > 0: out.append((float(q[0]), float(q[1])))
    return out

def clean_like_networks(g, X):
    """Same pipeline the networks went through: detrend, band-pass both, regress."""
    g = detrend(g, type="linear"); X = detrend(X, axis=0, type="linear")
    b, a = butter(2, [LO/(0.5/TR), HI/(0.5/TR)], btype="band")
    g = filtfilt(b, a, g); X = filtfilt(b, a, X, axis=0)
    D = np.column_stack([np.ones(len(g)), X])
    beta, *_ = np.linalg.lstsq(D, g, rcond=None)
    return g - D @ beta

rows = []
for f in sorted(glob.glob(f"{TSD}/sub-*_run-*.tsv")):
    base = os.path.basename(f); sub = base.split("_")[0]
    run = re.search(r"_(run-\d+)\.tsv", base).group(1)
    names = open(f).readline().strip().split("\t")
    Y = np.loadtxt(f, skiprows=1); idx = {n: i for i, n in enumerate(names)}
    T = Y.shape[0]

    conf = f"{ROOT}/FSL/confounds/{sub}/{sub}_{run}_confounds.txt"
    # Run labels are NOT consistent across subjects: four use zero-padding (run-01) and the
    # rest do not (run-1). extract_network_ts.py normalises with _run-0*(\d+)_, and its output
    # filenames are unpadded, so matching the literal label here silently drops those four
    # subjects. Match on the run NUMBER instead.
    rn = int(run.split("-")[1])
    fmri = [q for q in glob.glob(f"{ROOT}/fmriprep/{sub}/ses-*/func/{sub}_ses-*_task-IMAGEN_run-*_desc-confounds_timeseries.tsv")
            if int(re.search(r"_run-0*(\d+)_", os.path.basename(q)).group(1)) == rn]
    if not os.path.exists(conf) or not fmri: continue
    X = np.loadtxt(conf)
    hdr = open(fmri[0]).readline().rstrip("\n").split("\t")
    if "global_signal" not in hdr: continue
    gi = hdr.index("global_signal")
    g = np.genfromtxt(fmri[0], delimiter="\t", skip_header=1, usecols=[gi])
    g = np.nan_to_num(g, nan=np.nanmean(g))
    # the confound file has one fewer row than the BOLD in this dataset; align on the tail
    n = min(len(g), X.shape[0], T)
    g, X, Y = g[-n:], X[-n:], Y[-n:]
    gc = clean_like_networks(g, X)

    d = Y[:, idx["DMN_pfc_med"]]; e = Y[:, idx["ECN_pfc_med"]]
    for mk, mode in (("Sense", "Dec"), ("Judge", "Ana")):
        for ck in ("N", "S"):
            for on, dur in read_ev(f"{ROOT}/FSL/evs/{sub}/{sub}_{run}_Maint_{mk}_{ck}.txt"):
                a0 = max(int(np.ceil((on + SHIFT) / TR)), 0); b0 = min(int(np.floor((on + dur) / TR)), n)
                if b0 - a0 < MIN_TR: continue
                dd, ee, gg = d[a0:b0], e[a0:b0], gc[a0:b0]
                r12 = np.corrcoef(dd, ee)[0, 1]
                r1g = np.corrcoef(dd, gg)[0, 1]; r2g = np.corrcoef(ee, gg)[0, 1]
                den = np.sqrt((1 - r1g**2) * (1 - r2g**2))
                pr = (r12 - r1g * r2g) / den if den > 1e-8 else np.nan
                rows.append((sub, mode, r12, pr, r1g, r2g))

if not rows: sys.exit("no usable blocks — check paths")
import collections
agg = collections.defaultdict(list)
for sub, mode, r12, pr, r1g, r2g in rows: agg[(sub, mode)].append((r12, pr, r1g, r2g))
fz = lambda r: np.arctanh(np.clip(r, -0.999999, 0.999999))
subs = sorted({s for s, _ in agg})
raw_d, raw_a, par_d, par_a, g1, g2 = [], [], [], [], [], []
for s in subs:
    if (s, "Dec") not in agg or (s, "Ana") not in agg: continue
    D = np.array(agg[(s, "Dec")]); A = np.array(agg[(s, "Ana")])
    if np.isnan(D[:, 1]).all() or np.isnan(A[:, 1]).all(): continue
    raw_d.append(np.nanmean(fz(D[:, 0]))); raw_a.append(np.nanmean(fz(A[:, 0])))
    par_d.append(np.nanmean(fz(D[:, 1]))); par_a.append(np.nanmean(fz(A[:, 1])))
    g1.append(np.nanmean(D[:, 2]) - np.nanmean(A[:, 2])); g2.append(np.nanmean(D[:, 3]) - np.nanmean(A[:, 3]))

from scipy import stats
def rep(a, b, lab):
    a, b = np.array(a), np.array(b); d = a - b
    t, p = stats.ttest_rel(a, b); n = len(d)
    ci = stats.t.interval(0.95, n-1, loc=d.mean(), scale=stats.sem(d))
    print(f"{lab:44s} b = {d.mean():+.4f}  [{ci[0]:+.4f}, {ci[1]:+.4f}]  t({n-1}) = {t:+.2f}  p = {p:.4g}  dz = {d.mean()/d.std(ddof=1):+.2f}")

print(f"\nn = {len(raw_d)} participants, {len(rows)} blocks\n")
rep(raw_d, raw_a, "H4 raw (per-block estimator)")
rep(par_d, par_a, "H4 with fMRIPrep global_signal partialled")
print(f"\nproportion of the raw effect surviving: {100*(np.mean(par_d)-np.mean(par_a))/(np.mean(raw_d)-np.mean(raw_a)):.0f}%")
print(f"\nalignment of each network with global_signal (Dec - Ana):")
print(f"  DMN_pfc {np.mean(g1):+.4f}   ECN_pfc {np.mean(g2):+.4f}")
