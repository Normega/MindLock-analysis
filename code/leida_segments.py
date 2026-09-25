#!/usr/bin/env python3
"""
leida_segments.py — cut task parcel time series into contiguous imagery blocks for LEiDA.

LEiDA needs CONTIGUOUS segments: the Hilbert transform's instantaneous phase is only
meaningful within an unbroken stretch of signal. build_connectivity.py demeans and
concatenates blocks before correlating, which is fine for a correlation but would
create phase discontinuities at every join. So this emits one row per TR with a
`block` label, and R applies the Hilbert transform per block and drops the edges.

Block definition is IDENTICAL to build_connectivity.py: same EV files, same +5 s
haemodynamic shift, same unshifted block end, same MIN_TR. Window defaults to
genmaint per LEiDA_plan.md D3 (longer contiguous segments -> better phase estimation).

Reads : group/leida/parcel_ts_task/bp<band>/<sub>_run-<n>.tsv
        FSL/evs/<sub>/<sub>_run-<n>_<evtag>_<frame>_<content>.txt
Writes: group/leida/segments/<window>/<sub>_<mode>.tsv   (parcels + block column)

Usage: python3 code/leida_segments.py [--window genmaint] [--band 0.04-0.07] [--shift 5.0]
"""
import argparse, os, glob, sys
import numpy as np

ROOT = os.environ.get("MINDLOCK_ROOT", "/media/normega/BigStore/Mindlock")
TR = 0.8
MIN_TR = 20          # a usable block (same as build_connectivity.py)
MIN_TOTAL = 100      # a usable subject x condition series
# Sense = Decentered, Judge = Analytic (see memory/mindlock-terminology.md)
MODES = {"Decentered": "Sense", "Analytic": "Judge"}
CONTENTS = ["N", "S"]


def read_ev(path):
    """3-column FSL EV -> [(onset, duration)]; skips '0 0 0' null events."""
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


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--window", default="genmaint", choices=["maint", "genmaint"])
    ap.add_argument("--band", default="0.04-0.07")
    ap.add_argument("--shift", type=float, default=5.0)
    a = ap.parse_args()
    evtag = {"maint": "Maint", "genmaint": "GenMaint"}[a.window]

    tsd = f"{ROOT}/group/leida/parcel_ts_task/bp{a.band}"
    outd = f"{ROOT}/group/leida/segments/{a.window}"
    os.makedirs(outd, exist_ok=True)
    cols = [f"P{i:03d}_med" for i in range(1, 91)]

    subs = sorted({os.path.basename(f).split("_")[0] for f in glob.glob(f"{tsd}/*_run-*.tsv")})
    if not subs:
        sys.exit(f"no parcel time series under {tsd} — run extract_network_ts.py --parcels first")
    print(f"{len(subs)} subjects, window={a.window}, shift={a.shift}s -> {outd}", flush=True)

    qc, kept = [], 0
    for sub in subs:
        for mode, frame in MODES.items():
            rows, blk = [], 0
            for run in (1, 2, 3, 4):
                f = f"{tsd}/{sub}_run-{run}.tsv"
                if not os.path.exists(f):
                    continue
                ts = np.genfromtxt(f, delimiter="\t", names=True)
                M = np.column_stack([ts[c] for c in cols])
                n_tr = M.shape[0]
                for content in CONTENTS:
                    ev = f"{ROOT}/FSL/evs/{sub}/{sub}_run-{run}_{evtag}_{frame}_{content}.txt"
                    for on, dur in read_ev(ev):
                        i0 = int(np.ceil((on + a.shift) / TR))
                        i1 = int(np.floor((on + dur) / TR))
                        i0, i1 = max(i0, 0), min(i1, n_tr)
                        if i1 - i0 < MIN_TR:
                            continue
                        blk += 1
                        seg = M[i0:i1]
                        seg = seg - seg.mean(0)          # demean within block, as upstream
                        for r in seg:
                            rows.append(np.concatenate(([blk], r)))
            if not rows:
                qc.append(f"{sub} {mode}: no usable blocks")
                continue
            A = np.asarray(rows)
            if A.shape[0] < MIN_TOTAL:
                qc.append(f"{sub} {mode}: only {A.shape[0]} TRs — dropped")
                continue
            out = f"{outd}/{sub}_{mode}.tsv"
            np.savetxt(out, A, fmt="%.6e", delimiter="\t",
                       header="block\t" + "\t".join(cols), comments="")
            kept += 1
            print(f"  {sub} {mode}: {blk} blocks, {A.shape[0]} TRs", flush=True)

    print(f"\nwrote {kept} subject x mode files")
    if qc:
        print(f"QC ({len(qc)}):")
        for q in qc:
            print("  " + q)


if __name__ == "__main__":
    main()
