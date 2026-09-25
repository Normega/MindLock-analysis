#!/usr/bin/env python
"""aal90_tfnbs.py — Threshold-Free Network-Based Statistic on the AAL-90 mode difference.

WHY, GIVEN NBS ALREADY WORKED. NBS controls the family-wise error rate at ANY given threshold,
but the threshold is arbitrary and the result depends on it — ours ranged p = .059 to .002
across t = 2.0 to 3.5. Reporting a range is honest but weak. TFNBS (Baggio et al., 2018) applies
the TFCE idea to networks: for every edge it integrates component EXTENT over a continuum of
thresholds, so no threshold is chosen and every edge gets its own family-wise-corrected p. It
also localises to edges rather than to one component, which NBS cannot do — an NBS component is
significant as a whole, and no individual edge within it is licensed.

score(e) = sum over h of  extent(component containing e at h)^E  *  h^H  *  dh

with E = 0.5, H = 3 as in TFCE. Permutation is sign-flipping of the per-participant difference
matrices — the correct exchangeability for a within-participant paired contrast — and the null
is built on the MAXIMUM score across edges, giving family-wise control.

Writes: group/connectivity/aal90_tfnbs.txt
"""
import os, glob, re, sys
import numpy as np

ROOT = os.environ.get("MINDLOCK_ROOT", "/media/normega/BigStore/Mindlock")
TR, SHIFT, MIN_TR, MIN_TOTAL, NP = 0.8, 5.0, 20, 100, 90
NPERM = int(os.environ.get("NPERM", "2000"))
E, H, NSTEP = 0.5, 3.0, 40
TSD = f"{ROOT}/group/leida/parcel_ts_task/bp0.01-0.1"
rng = np.random.default_rng(23)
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
Dm = np.stack([Z[(s, "Dec")] - Z[(s, "Ana")] for s in subs])
n = len(subs); iu = np.triu_indices(NP, 1); Ed = Dm[:, iu[0], iu[1]]
NE = Ed.shape[1]

def tvals(sign):
    X = Ed * sign[:, None]
    return X.mean(0) / (X.std(0, ddof=1) / np.sqrt(n) + 1e-12)

def tfnbs(t):
    """integrate component extent over thresholds; returns per-edge score"""
    sc = np.zeros(NE)
    tmax = t.max()
    if tmax <= 0: return sc
    hs = np.linspace(tmax / NSTEP, tmax, NSTEP); dh = hs[1] - hs[0] if NSTEP > 1 else tmax
    for h in hs:
        m = t > h
        if not m.any(): continue
        adj = np.zeros((NP, NP), bool)
        adj[iu[0][m], iu[1][m]] = True; adj |= adj.T
        lab = -np.ones(NP, int); cur = 0
        for s0 in range(NP):
            if lab[s0] >= 0 or not adj[s0].any(): continue
            st = [s0]; lab[s0] = cur
            while st:
                u = st.pop()
                for v in np.flatnonzero(adj[u] & (lab < 0)):
                    lab[v] = cur; st.append(v)
            cur += 1
        if cur == 0: continue
        el = np.where(m, lab[iu[0]], -1)
        cnt = np.bincount(el[el >= 0], minlength=cur)      # edges per component
        sc[m] += (cnt[el[m]] ** E) * (h ** H) * dh
    return sc

lines = []
def W(x=""):
    print(x); lines.append(x)
W("Threshold-Free Network-Based Statistic, AAL-90 mode difference")
W(f"N = {n}, {NE} edges, E = {E}, H = {H}, {NSTEP} threshold steps, {NPERM} sign-flips.")
W("No threshold is chosen; every edge receives a family-wise-corrected p from the")
W("permutation distribution of the MAXIMUM score.")
W("")
for direction, sgn in (("Dec>Ana", 1.0), ("Ana>Dec", -1.0)):
    obs = tfnbs(sgn * tvals(np.ones(n)))
    null = np.empty(NPERM)
    for i in range(NPERM):
        null[i] = tfnbs(sgn * tvals(rng.choice([-1.0, 1.0], size=n))).max()
    pfwe = np.array([(1 + (null >= o).sum()) / (NPERM + 1) for o in obs])
    sig = np.flatnonzero(pfwe < .05)
    W(f"=== {direction}: {len(sig)} of {NE} edges survive FWE < .05 ===")
    if len(sig):
        nodes = sorted(set(iu[0][sig]) | set(iu[1][sig]))
        from collections import Counter
        cnt = Counter(system(NAMES[i]) for i in nodes)
        W(f"  spanning {len(nodes)} nodes: " + ", ".join(f"{k} {v}" for k, v in cnt.most_common()))
        W(f"  strongest edges (lowest p_FWE):")
        for e in sig[np.argsort(pfwe[sig])][:12]:
            W(f"    {NAMES[iu[0][e]]:22s} -- {NAMES[iu[1][e]]:22s}  p_FWE = {pfwe[e]:.4f}")
        np.save(f"{ROOT}/group/connectivity/tfnbs_{direction.replace('>','_gt_')}_pfwe.npy", pfwe)
    W("")
out = f"{ROOT}/group/connectivity/aal90_tfnbs.txt"
open(out, "w").write("\n".join(lines) + "\n")
print(f"wrote {out}")
