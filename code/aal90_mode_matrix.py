#!/usr/bin/env python
"""aal90_mode_matrix.py — the Decentered-minus-Analytic connectivity difference over AAL-90.

WHY. The 21-pair CAREN matrix showed the mode effect is ECN-centred rather than specific to the
registered prefrontal dyad. That rests on one parcellation with five networks, three of which
are large and coarse. This repeats the question at 90 regions, which can show whether the
pattern is genuinely organised around executive-control cortex or is an artefact of how CAREN
draws its network boundaries.

The band (0.01-0.1 Hz) and window (maintenance) are matched to the connectivity analysis, NOT
to LEiDA's 0.04-0.07/genmaint, so this is a parcellation change and nothing else.

WHAT IS COMPUTED.
  1. Per participant and mode: 90x90 Fisher-z correlation over concatenated maintenance blocks,
     segmented exactly as build_connectivity.py does.
  2. Delta = Decentered - Analytic per participant; the group mean Delta is the object of
     interest.
  3. NODAL STRENGTH -- each region's mean Delta across its 89 partners, tested against zero
     across participants with FDR. This asks which regions drive the effect.
  4. EIGENDECOMPOSITION of the mean Delta. If one integrative mode dominates, the leading
     eigenvector's loadings say which regions define it. This is the "PCA" step: PCA across
     PARTICIPANTS would describe individual differences in the difference score, which this
     dataset has already shown to have no reliable between-participant variance, so the
     structure of the GROUP mean is the answerable question.

A NOTE ON WHAT THIS CANNOT DO. AAL is anatomical, not functional, so "ECN" is not a label here.
Regions are assigned to canonical systems post hoc by name for interpretation only, and that
assignment is coarse.

Writes: group/connectivity/aal90_mode_matrix.txt
"""
import os, glob, re, sys
import numpy as np
from scipy import stats

ROOT = os.environ.get("MINDLOCK_ROOT", "/media/normega/BigStore/Mindlock")
TR, SHIFT, MIN_TR, MIN_TOTAL, NP = 0.8, 5.0, 20, 100, 90
TSD = f"{ROOT}/group/leida/parcel_ts_task/bp0.01-0.1"

# AAL-90 label order is fixed; group by name for interpretation only.
AAL = ["Precentral","Frontal_Sup","Frontal_Sup_Orb","Frontal_Mid","Frontal_Mid_Orb",
 "Frontal_Inf_Oper","Frontal_Inf_Tri","Frontal_Inf_Orb","Rolandic_Oper","Supp_Motor_Area",
 "Olfactory","Frontal_Sup_Medial","Frontal_Med_Orb","Rectus","Insula","Cingulum_Ant",
 "Cingulum_Mid","Cingulum_Post","Hippocampus","ParaHippocampal","Amygdala","Calcarine","Cuneus",
 "Lingual","Occipital_Sup","Occipital_Mid","Occipital_Inf","Fusiform","Postcentral",
 "Parietal_Sup","Parietal_Inf","SupraMarginal","Angular","Precuneus","Paracentral_Lobule",
 "Caudate","Putamen","Pallidum","Thalamus","Heschl","Temporal_Sup","Temporal_Pole_Sup",
 "Temporal_Mid","Temporal_Pole_Mid","Temporal_Inf"]
NAMES = [f"{n}_{s}" for n in AAL for s in ("L","R")]        # AAL orders L,R per region
def system(n):
    b = n.rsplit("_",1)[0]
    if b in ("Frontal_Mid","Frontal_Inf_Oper","Frontal_Inf_Tri","Parietal_Inf","Frontal_Sup"): return "ECN/FPN"
    if b in ("Frontal_Sup_Medial","Frontal_Med_Orb","Cingulum_Post","Precuneus","Angular",
             "Hippocampus","ParaHippocampal","Rectus","Frontal_Sup_Orb"): return "DMN"
    if b in ("Insula","Cingulum_Ant","Rolandic_Oper","Putamen","Pallidum","Amygdala"): return "SAL"
    if b in ("Precentral","Postcentral","Supp_Motor_Area","Paracentral_Lobule","Heschl",
             "SupraMarginal","Temporal_Sup"): return "SMN"
    if b in ("Calcarine","Cuneus","Lingual","Occipital_Sup","Occipital_Mid","Occipital_Inf",
             "Fusiform"): return "VIS"
    return "other"

def read_ev(p):
    if not os.path.exists(p): return []
    out=[]
    for line in open(p):
        q=line.split()
        if len(q)>=2 and float(q[1])>0: out.append((float(q[0]),float(q[1])))
    return out

pool={}
for f in sorted(glob.glob(f"{TSD}/sub-*_run-*.tsv")):
    b=os.path.basename(f); sub=b.split("_")[0]; run=re.search(r"_(run-\d+)\.tsv",b).group(1)
    names=open(f).readline().strip().split("\t"); idx={n:i for i,n in enumerate(names)}
    X=np.loadtxt(f,skiprows=1); T=X.shape[0]
    cols=[idx[f"P{p:03d}_med"] for p in range(1,NP+1)]
    ts=X[:,cols]
    for mk,mode in (("Sense","Dec"),("Judge","Ana")):
        for ck in ("N","S"):
            for on,dur in read_ev(f"{ROOT}/FSL/evs/{sub}/{sub}_{run}_Maint_{mk}_{ck}.txt"):
                a0=max(int(np.ceil((on+SHIFT)/TR)),0); b0=min(int(np.floor((on+dur)/TR)),T)
                if b0-a0<MIN_TR: continue
                seg=ts[a0:b0]; pool.setdefault((sub,mode),[]).append(seg-seg.mean(0))

fz=lambda r: np.arctanh(np.clip(r,-0.999999,0.999999))
Z={}
for k,segs in pool.items():
    M=np.vstack(segs)
    if M.shape[0]<MIN_TOTAL: continue
    C=np.corrcoef(M,rowvar=False); np.fill_diagonal(C,0.0); Z[k]=fz(C)
subs=sorted({s for s,_ in Z if (s,"Dec") in Z and (s,"Ana") in Z})
if len(subs)<20: sys.exit(f"only {len(subs)} participants — extraction may be incomplete")
D=np.stack([Z[(s,"Dec")]-Z[(s,"Ana")] for s in subs])       # subjects x 90 x 90
mean=D.mean(0)

# nodal strength
nodal=D.sum(2)/(NP-1)                                        # subjects x 90
t,p=stats.ttest_1samp(nodal,0,axis=0)
o=np.argsort(p); q=np.empty_like(p); rm=1.0
for k in range(NP-1,-1,-1): rm=min(rm,p[o[k]]*NP/(k+1)); q[o[k]]=min(rm,1.0)

# leading eigenvector of the group-mean difference
w,v=np.linalg.eigh(mean); order=np.argsort(np.abs(w))[::-1]
w,v=w[order],v[:,order]
lead=v[:,0]
if lead.sum()<0: lead=-lead; 
expl=np.abs(w)/np.abs(w).sum()

out=f"{ROOT}/group/connectivity/aal90_mode_matrix.txt"
with open(out,"w") as fh:
    def W(x=""): print(x); fh.write(x+"\n")
    W("AAL-90 connectivity difference (Decentered - Analytic), maintenance, 0.01-0.1 Hz")
    W(f"Generated by code/aal90_mode_matrix.py. N = {len(subs)}, Fisher-z, {NP} regions, "
      f"{NP*(NP-1)//2} pairs.")
    W("Band and window matched to the CAREN connectivity analysis, so this is a parcellation")
    W("change only. AAL is anatomical; system labels are post hoc, by name, for interpretation.")
    W("")
    W(f"mean off-diagonal difference: {mean[~np.eye(NP,dtype=bool)].mean():+.4f}")
    W(f"leading eigenvalue explains {100*expl[0]:.1f}% of |spectrum|; next {100*expl[1]:.1f}%")
    W("")
    W("=== NODAL STRENGTH: regions whose coupling changes most (FDR < .05) ===")
    W(f"{'region':24s} {'system':9s} {'mean d':>8s} {'t':>7s} {'p_FDR':>8s} {'eigvec':>8s}")
    sig=[i for i in np.argsort(-nodal.mean(0)) if q[i]<.05]
    for i in sig[:20]:
        W(f"{NAMES[i]:24s} {system(NAMES[i]):9s} {nodal[:,i].mean():+8.4f} {t[i]:+7.2f} "
          f"{q[i]:8.4f} {lead[i]:+8.3f}")
    W(f"\n{len(sig)} of {NP} regions survive FDR")
    W("")
    W("=== by system: how many regions survive, and mean nodal change ===")
    W(f"{'system':10s} {'n regions':>10s} {'n sig':>7s} {'% sig':>7s} {'mean d':>9s}")
    for sysname in ["ECN/FPN","DMN","SMN","SAL","VIS","other"]:
        ii=[i for i in range(NP) if system(NAMES[i])==sysname]
        if not ii: continue
        ns=sum(1 for i in ii if q[i]<.05)
        W(f"{sysname:10s} {len(ii):10d} {ns:7d} {100*ns/len(ii):6.0f}% {nodal[:,ii].mean():+9.4f}")
print(f"\nwrote {out}")
