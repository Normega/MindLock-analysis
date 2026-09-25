#!/usr/bin/env python
"""aal90_nbs.py — Network-Based Statistic on the AAL-90 mode difference.

WHY THIS AND NOT MORE EDGE-WISE TESTING. Edge-wise FDR over 4,005 edges found nothing, and
system-pair averaging found nothing either. Those two failures have opposite causes: FDR is
punishing because it treats every edge as an independent test, while system averaging dilutes
by lumping strong edges with null ones inside a coarse, anatomically-defined block. The
Network-Based Statistic (Zalesky, Fornito & Bullmore, 2010) sits between them. It thresholds
the edge statistics, finds CONNECTED COMPONENTS in the surviving graph, and tests component
SIZE against a permutation null. A distributed set of individually-weak edges that happen to
form one connected subnetwork is exactly what it is built to detect, and exactly what an
ECN-centred integration effect would look like.

It is also genuinely DATA-DRIVEN in the sense asked for: no network assignment is used
anywhere. Whether the surviving component turns out to be ECN-centred is an OUTPUT, not a
constraint — which makes it a real test of the CAREN-derived framing rather than a restatement.

THRESHOLD DEPENDENCE IS INHERENT and is handled by reporting a range rather than choosing one.
NBS controls the family-wise error rate over components at any given threshold, but the
threshold itself is arbitrary, so a result that appears at one value only should be distrusted.

Permutation is sign-flipping of the per-participant difference matrices, which is the correct
exchangeability for a within-participant paired contrast.

Writes: group/connectivity/aal90_nbs.txt
"""
import os, glob, re, sys
import numpy as np
from scipy import stats

ROOT = os.environ.get("MINDLOCK_ROOT", "/media/normega/BigStore/Mindlock")
TR, SHIFT, MIN_TR, MIN_TOTAL, NP = 0.8, 5.0, 20, 100, 90
NPERM = int(os.environ.get("NPERM", "5000"))
TSD = f"{ROOT}/group/leida/parcel_ts_task/bp0.01-0.1"
rng = np.random.default_rng(11)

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
iu = np.triu_indices(NP, 1)
E = D[:, iu[0], iu[1]]                      # subjects x edges

def tvals(sign):
    X = E * sign[:, None]
    m = X.mean(0); sd = X.std(0, ddof=1)
    return m / (sd / np.sqrt(n) + 1e-12)

def components(mask):
    """connected components over the suprathreshold edge set; returns list of edge counts"""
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
        sub_adj = adj[np.ix_(nodes, nodes)]
        out.append((int(sub_adj.sum() // 2), nodes))
    return out

t_obs = tvals(np.ones(n))
lines = []
def W(x=""):
    print(x); lines.append(x)
W(f"Network-Based Statistic, AAL-90 mode difference (Decentered - Analytic)")
W(f"N = {n}, {len(E[0])} edges, {NPERM} sign-flip permutations. Data-driven: no network")
W(f"assignment is used to define components.")
W("")
W(f"{'thresh':>7s} {'direction':<10s} {'largest comp (edges)':>21s} {'nodes':>6s} {'p_FWE':>8s}")
survivors = []
for thr in (2.0, 2.5, 3.0, 3.5):
    for direction, sgn in (("Dec>Ana", 1), ("Ana>Dec", -1)):
        mask = (sgn * t_obs) > thr
        comps = components(mask)
        if not comps:
            W(f"{thr:7.1f} {direction:<10s} {'0':>21s} {'0':>6s} {'-':>8s}"); continue
        comps.sort(key=lambda c: -c[0]); obs, nodes = comps[0]
        null = np.empty(NPERM)
        for i in range(NPERM):
            sflip = rng.choice([-1.0, 1.0], size=n)
            tp = tvals(sflip)
            cp = components((sgn * tp) > thr)
            null[i] = max((c[0] for c in cp), default=0)
        p = (1 + (null >= obs).sum()) / (NPERM + 1)
        W(f"{thr:7.1f} {direction:<10s} {obs:21d} {len(nodes):6d} {p:8.4f}")
        if p < .05: survivors.append((thr, direction, obs, nodes, p))

W("")
if not survivors:
    W("No component survives FWE correction at any threshold in either direction.")
else:
    W("=== SURVIVING COMPONENTS: which regions, and which systems ===")
    for thr, direction, obs, nodes, p in survivors:
        W(f"\nthreshold t > {thr}, {direction}: {obs} edges over {len(nodes)} nodes, p_FWE = {p:.4f}")
        from collections import Counter
        cnt = Counter(system(NAMES[i]) for i in nodes)
        W("  systems represented: " + ", ".join(f"{k} {v}" for k, v in cnt.most_common()))
        W("  regions: " + ", ".join(sorted(NAMES[i] for i in nodes)[:24]))
out = f"{ROOT}/group/connectivity/aal90_nbs.txt"
open(out, "w").write("\n".join(lines) + "\n")
print(f"\nwrote {out}")
