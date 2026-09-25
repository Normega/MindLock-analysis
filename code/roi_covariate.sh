#!/usr/bin/env bash
# roi_covariate.sh <A|B>
# EXPLORATORY, two-sided ROI brain-behavior analysis (not pre-registered).
# For each (ROI, cope) test, correlate every subject's mean cope value with the 3
# dispositional covariates: ffmq_total; RRS-10 total (RRS_brooding+RRS_reflection); profileScore.
# Reports zero-order r [95% CI] p AND partial r (controlling the other two traits), all two-sided.
#
# Copes (subject-level, merged in SUBS order by the group stage):
#   c1 Suicide-Neutral | c2 Dec-Anal interaction | c3 Decentered reactivity | c4 Analytic reactivity
# Group signs (Variant A): c3 negative on avg (decentering dampens), c4 positive (analytic amplifies).
# ROIs: H1pos/H2neg = functional corrected clusters (circular where cope matches the selection
#       contrast — flagged); OCC/INS/PCUN = anatomical Harvard-Oxford (independent, clean).
set -uo pipefail
V="${1:-A}"
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
. "$SCRIPTDIR/config.sh"
G="$MINDLOCK_ROOT/group/$V"
TMP="${TMPDIR:-/tmp}/roicov_$V"; mkdir -p "$TMP"

mapfile -t SUBS < <(for d in "$RESROOT_BASE/$V"/sub-*; do s=$(basename "$d"); \
  [ -f "$d/fe/cope1.feat/cope1.nii.gz" ] && echo "$s"; done | sort)
printf '%s\n' "${SUBS[@]}" > "$TMP/subjects.txt"
echo "variant $V: ${#SUBS[@]} subjects"

REF="$G/H1_SuiVsNeu/cope4d.nii.gz"
ATL="$FSLDIR/data/atlases/HarvardOxford/HarvardOxford-cort-maxprob-thr25-2mm.nii.gz"

# functional ROIs
# pcorr<.05 means corrp STRICTLY > 0.95, but fslmaths -thr is >= , so threshold half a
# quantisation step (1/NPERM) above 0.95 or voxels at exactly p=.05 are included.
# Matches cluster_tables.sh and prep_figdata.sh.
CTHR=$(awk -v n="${NPERM:-5000}" 'BEGIN{printf "%.6f", 0.95 + 0.5/n}')
fslmaths "$G/H1_SuiVsNeu/H1_SuiVsNeu_tfce_corrp_tstat1.nii.gz"  -thr "$CTHR" -bin "$TMP/roi_H1pos"
fslmaths "$G/H2_DecVsAnal/H2_DecVsAnal_tfce_corrp_tstat2.nii.gz" -thr "$CTHR" -bin "$TMP/roi_H2neg"
# anatomical ROIs (HO maxprob values): occipital=22,23,40,48 ; insula=2 ; precuneus=30
fslmaths "$ATL" -thr 22 -uthr 23 -bin "$TMP/a"; fslmaths "$ATL" -thr 40 -uthr 40 -bin "$TMP/b"
fslmaths "$ATL" -thr 48 -uthr 48 -bin "$TMP/c"; fslmaths "$TMP/a" -add "$TMP/b" -add "$TMP/c" -bin "$TMP/OCC_std"
fslmaths "$ATL" -thr 2  -uthr 2  -bin "$TMP/INS_std"
fslmaths "$ATL" -thr 30 -uthr 30 -bin "$TMP/PCUN_std"
for r in OCC INS PCUN; do
  flirt -in "$TMP/${r}_std" -ref "$REF" -applyxfm -usesqform -interp nearestneighbour -out "$TMP/roi_$r" 2>/dev/null
done

declare -A C4=( [c1]="$G/H1_SuiVsNeu/cope4d.nii.gz" [c2]="$G/H2_DecVsAnal/cope4d.nii.gz" \
                [c3]="$G/SE_reactivity_Dec/cope4d.nii.gz" [c4]="$G/SE_reactivity_Anal/cope4d.nii.gz" )
for roi in H1pos H2neg OCC INS PCUN; do for c in c1 c2 c3 c4; do
  fslmeants -i "${C4[$c]}" -m "$TMP/roi_$roi" --transpose > "$TMP/${roi}__${c}.txt" 2>/dev/null
done; done

# The `risk` covariate is overlaid from group/profileScore.csv when that file exists — the
# reproducible port in code/profile_score.R, which winsorises the ten "too many to
# individuate" depressive-episode answers instead of discarding them. group_analysis.sh does
# the same for the whole-brain H3_risk tests, and these ROI correlations have to use the same
# covariate or the supplement will disagree with the main text. ffmq and rumination are
# unaffected and still come from scalesWithComposite.csv.
"$FSLDIR/bin/fslpython" - "$TMP" "$MINDLOCK_ROOT/repo/Data/scalesWithComposite.csv" \
    "${RISK_CSV:-$MINDLOCK_ROOT/group/profileScore.csv}" <<'PY'
import sys, os, csv, math
TMP, CSV = sys.argv[1], sys.argv[2]
RISKCSV = sys.argv[3] if len(sys.argv) > 3 else ""
try:
    import numpy as np; HAVE_NP=True
except Exception:
    HAVE_NP=False
subs=[l.strip() for l in open(os.path.join(TMP,"subjects.txt")) if l.strip()]
def subid(s): return str(int(s.split("-")[1]))
rows={r["subid"]:r for r in csv.DictReader(open(CSV))}
if RISKCSV and os.path.exists(RISKCSV):
    for r in csv.DictReader(open(RISKCSV)):
        if r["subid"] in rows: rows[r["subid"]]["profileScore"] = r["profileScore"]
    print(f"risk covariate overlaid from {os.path.basename(RISKCSV)}")
def trait(w):
    o=[]
    for s in subs:
        r=rows.get(subid(s))
        try:
            if r is None: o.append(None)
            elif w=="ffmq": o.append(float(r["ffmq_total"]))
            elif w=="rum": o.append(float(r["RRS_brooding"])+float(r["RRS_reflection"]))
            elif w=="risk": o.append(float(r["profileScore"]))
        except Exception: o.append(None)
    return o
T={"ffmq":trait("ffmq"),"rumination":trait("rum"),"risk":trait("risk")}
def vec(n):
    p=os.path.join(TMP,n+".txt")
    return [float(x) for x in open(p).read().split()] if os.path.exists(p) else None
def tp(r,n):  # two-sided p from r
    if n<4 or abs(r)>=1: return float('nan')
    t=r*math.sqrt((n-2)/(1-r*r)); df=n-2
    def bcf(a,b,x):
        fp=1e-300;c=1;d=1-(a+b)*x/(a+1)
        d=1/(d if abs(d)>fp else fp);h=d
        for m in range(1,200):
            m2=2*m;aa=m*(b-m)*x/((a-1+m2)*(a+m2));d=1+aa*d;d=1/(d if abs(d)>fp else fp)
            c=1+aa/c;c=c if abs(c)>fp else fp;h*=d*c
            aa=-(a+m)*(a+b+m)*x/((a+m2)*(a+1+m2));d=1+aa*d;d=1/(d if abs(d)>fp else fp)
            c=1+aa/c;c=c if abs(c)>fp else fp;de=d*c;h*=de
            if abs(de-1)<3e-12: break
        return h
    def bi(a,b,x):
        if x<=0 or x>=1: return 0.0 if x<=0 else 1.0
        lb=math.lgamma(a+b)-math.lgamma(a)-math.lgamma(b)
        f=math.exp(lb+a*math.log(x)+b*math.log(1-x))
        return f*bcf(a,b,x)/a if x<(a+1)/(a+b+2) else 1-f*bcf(b,a,1-x)/b
    return bi(df/2,0.5,df/(df+t*t))
def pear(x,y):
    xy=[(a,b) for a,b in zip(x,y) if a is not None and b is not None]
    n=len(xy)
    if n<4: return (float('nan'),)*4+(n,)
    mx=sum(a for a,_ in xy)/n;my=sum(b for _,b in xy)/n
    sxy=sum((a-mx)*(b-my) for a,b in xy);sxx=sum((a-mx)**2 for a,_ in xy);syy=sum((b-my)**2 for _,b in xy)
    if sxx==0 or syy==0: return (float('nan'),)*4+(n,)
    r=sxy/math.sqrt(sxx*syy)
    z=math.atanh(max(min(r,.999999),-.999999));se=1/math.sqrt(n-3)
    lo=math.tanh(z-1.96*se);hi=math.tanh(z+1.96*se)
    return (r,lo,hi,tp(r,n),n)
def partial(xk,y):  # trait xk vs y, controlling other two traits; residualization OLS
    if not HAVE_NP: return (float('nan'),float('nan'),0)
    keys=[k for k in T]; others=[k for k in keys if k!=xk]
    idx=[i for i in range(len(subs)) if all(T[k][i] is not None for k in keys) and y[i] is not None]
    n=len(idx)
    if n< len(others)+4: return (float('nan'),float('nan'),n)
    Z=np.array([[1.0]+[T[o][i] for o in others] for i in idx])
    def resid(v):
        v=np.array([v[i] for i in idx]); beta,_,_,_=np.linalg.lstsq(Z,v,rcond=None); return v-Z@beta
    rx=resid([T[xk][i] for i in range(len(subs))]);ry=resid(y)
    denom=math.sqrt(float(rx@rx)*float(ry@ry))
    if denom==0: return (float('nan'),float('nan'),n)
    r=float(rx@ry)/denom
    return (r, tp(r,n-len(others)+2-2 if False else n- len(others)), n)  # df ~ n-1-#controls-1
# trait structure
print("\n=== Trait inter-correlations (two-sided) ===")
ks=list(T)
for i,a in enumerate(ks):
    for b in ks[i+1:]:
        r,lo,hi,p,n=pear(T[a],T[b]); print(f"  {a:11s} x {b:11s}: r={r:+.2f} [{lo:+.2f},{hi:+.2f}] p={p:.3f} (n={n})")
# focused tests: (ROI, cope, label, expected-direction note)
tests=[
 ("H1pos","c1","risk: overall Suicide-Neutral reactivity (circular ROI)"),
 ("OCC","c4","risk/rum: exaggerated ANALYTIC reactivity (occipital)"),
 ("INS","c4","risk/rum: exaggerated ANALYTIC reactivity (insula)"),
 ("H2neg","c4","ANALYTIC reactivity in H2 region"),
 ("PCUN","c3","ffmq(-)/risk(+): DECENTERED reduction deficit (precuneus)"),
 ("OCC","c3","ffmq(-)/risk(+): DECENTERED reduction deficit (occipital)"),
 ("H2neg","c3","DECENTERED reactivity in H2 region"),
 ("OCC","c2","rum(-)/ffmq: Dec-Anal interaction (occipital, clean)"),
 ("H2neg","c2","Dec-Anal interaction in H2 region (circular ROI)"),
]
print("\n=== Focused two-sided brain-behavior tests: zero-order r [95% CI] p  |  partial r p ===")
for roi,cp,lab in tests:
    y=vec(f"{roi}__{cp}")
    if y is None: print(f"  {lab}: (missing)"); continue
    print(f"\n  {lab}")
    for k in ("ffmq","rumination","risk"):
        r,lo,hi,p,n=pear(T[k],y); pr,pp,pn=partial(k,y)
        star="*" if (p==p and p<.05) else " "
        pstar="*" if (pp==pp and pp<.05) else " "
        prtxt=f"{pr:+.2f} p={pp:.3f}{pstar}" if pr==pr else "n/a"
        print(f"     {k:11s}: r={r:+.2f} [{lo:+.2f},{hi:+.2f}] p={p:.3f}{star} (n={n})   partial {prtxt}")
print("\n* p<.05 two-sided, UNCORRECTED, single ROI mean — exploratory/hypothesis-generating (small N).")
PY
echo "ROIs & vectors in $TMP"
