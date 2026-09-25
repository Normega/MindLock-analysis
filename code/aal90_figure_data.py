#!/usr/bin/env python
"""aal90_figure_data.py — the four CSVs Figure 4 (the AAL-90 subnetwork) is drawn from.

WHY THIS EXISTS. aal90_nodes.csv, aal90_mean_diff.csv, aal90_tstat.csv and
aal90_nbs_edges.csv were produced ad hoc in August 2026 and no script wrote them. When the
sample changed to N = 56, aal90_nbs.py and aal90_tfnbs.py were re-run and their text outputs
updated, but these four files did not — so the figure kept drawing the N = 55 matrix and the
N = 55 component under a rebuilt timestamp. Same failure as H4_alternative_accounts.txt, same
fix: make it a script.

Computation is IDENTICAL to aal90_nbs.py (which this file re-uses directly for the
segmentation and system labels): maintenance blocks, +5 s haemodynamic shift, >= 20 TR per
block, block-wise demeaning, concatenation within mode collapsing content, >= 100 TR total,
median parcel signal, Fisher-z, paired difference Decentered - Analytic.

The edge list is the largest connected component at the HIGHEST edge-forming threshold that
survives FWE correction, which is what panel B draws. Panel C reads its own curve straight
out of aal90_nbs.txt.

Writes: group/connectivity/aal90_{nodes,mean_diff,tstat,nbs_edges}.csv
Usage:  python3 code/aal90_figure_data.py
"""
import os, glob, re, csv
import numpy as np

ROOT = os.environ.get("MINDLOCK_ROOT", "/media/normega/BigStore/Mindlock")
TR, SHIFT, MIN_TR, MIN_TOTAL, NP = 0.8, 5.0, 20, 100, 90
TSD = f"{ROOT}/group/leida/parcel_ts_task/bp0.01-0.1"
OUT = f"{ROOT}/group/connectivity"

# NAMES and system() come from aal90_mode_matrix.py's header block, exactly as aal90_nbs.py
# imports them — one definition of the AAL label order and the post-hoc system mapping.
exec(open(f"{ROOT}/code/aal90_mode_matrix.py").read().split("pool={}")[0].split('"""', 2)[2])

def read_ev(p):
    if not os.path.exists(p): return []
    o = []
    for l in open(p):
        q = l.split()
        if len(q) >= 2 and float(q[1]) > 0: o.append((float(q[0]), float(q[1])))
    return o

pool = {}
for f in sorted(glob.glob(f"{TSD}/sub-*_run-*.tsv")):
    b = os.path.basename(f); sub = b.split("_")[0]
    run = re.search(r"_(run-\d+)\.tsv", b).group(1)
    nm = open(f).readline().strip().split("\t"); ix = {n: i for i, n in enumerate(nm)}
    X = np.loadtxt(f, skiprows=1); T = X.shape[0]
    ts = X[:, [ix[f"P{p:03d}_med"] for p in range(1, NP + 1)]]
    for mk, mo in (("Sense", "Dec"), ("Judge", "Ana")):
        for ck in ("N", "S"):
            for on, du in read_ev(f"{ROOT}/FSL/evs/{sub}/{sub}_{run}_Maint_{mk}_{ck}.txt"):
                a = max(int(np.ceil((on + SHIFT) / TR)), 0); c = min(int(np.floor((on + du) / TR)), T)
                if c - a < MIN_TR: continue
                s = ts[a:c]; pool.setdefault((sub, mo), []).append(s - s.mean(0))

fz = lambda r: np.arctanh(np.clip(r, -0.999999, 0.999999))
Z = {}
for k, sg in pool.items():
    M = np.vstack(sg)
    if M.shape[0] < MIN_TOTAL: continue
    C = np.corrcoef(M, rowvar=False); np.fill_diagonal(C, 0.0); Z[k] = fz(C)
subs = sorted({s for s, _ in Z if (s, "Dec") in Z and (s, "Ana") in Z})
D = np.stack([Z[(s, "Dec")] - Z[(s, "Ana")] for s in subs])
n = len(subs)
print(f"N = {n} participants with both modes")

mean_diff = D.mean(0)
sd = D.std(0, ddof=1)
tstat = mean_diff / (sd / np.sqrt(n) + 1e-12)
np.fill_diagonal(mean_diff, 0.0); np.fill_diagonal(tstat, 0.0)

np.savetxt(f"{OUT}/aal90_mean_diff.csv", mean_diff, delimiter=",", fmt="%.6f")
np.savetxt(f"{OUT}/aal90_tstat.csv", tstat, delimiter=",", fmt="%.6f")
with open(f"{OUT}/aal90_nodes.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["idx", "name", "system"])
    for i, nmm in enumerate(NAMES[:NP], 1):
        w.writerow([i, nmm, system(nmm)])

# --- the surviving component, at the highest threshold that survives -------------
iu = np.triu_indices(NP, 1)

def components(mask):
    adj = np.zeros((NP, NP), bool)
    adj[iu[0][mask], iu[1][mask]] = True; adj |= adj.T
    seen = np.zeros(NP, bool); out = []
    for s0 in range(NP):
        if seen[s0] or not adj[s0].any(): continue
        stack = [s0]; seen[s0] = True; nodes = []
        while stack:
            u = stack.pop(); nodes.append(u)
            for v in np.flatnonzero(adj[u] & ~seen):
                seen[v] = True; stack.append(v)
        out.append((nodes, adj[np.ix_(nodes, nodes)].sum() // 2))
    return out

# Which thresholds survived is read from aal90_nbs.txt rather than re-permuted here, so the
# figure and the text can never disagree about which component is the surviving one.
surv = []
for l in open(f"{OUT}/aal90_nbs.txt"):
    f = l.split()
    if len(f) == 5 and f[1] == "Dec>Ana":
        try:
            thr, p = float(f[0]), float(f[4])
        except ValueError:
            continue
        if p < .05: surv.append((thr, p))
if not surv:
    raise SystemExit("no Dec>Ana component survives in aal90_nbs.txt — nothing to draw")
thr, p = max(surv)
t_flat = tstat[iu]
comps = components(t_flat > thr)
comps.sort(key=lambda c: -c[1])
nodes, nedge = comps[0]
nodeset = set(nodes)
rows = []
for a, b in zip(iu[0], iu[1]):
    if a in nodeset and b in nodeset and tstat[a, b] > thr:
        rows.append((a + 1, b + 1, round(float(tstat[a, b]), 4)))
with open(f"{OUT}/aal90_nbs_edges.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["i", "j", "t"]); w.writerows(rows)
print(f"component at t > {thr} (p_FWE = {p:.4f}): {len(rows)} edges over {len(nodes)} nodes")
print(f"wrote aal90_nodes.csv, aal90_mean_diff.csv, aal90_tstat.csv, aal90_nbs_edges.csv in {OUT}")
