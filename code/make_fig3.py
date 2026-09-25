#!/usr/bin/env python
"""Figure 3 (H2): brain montage (Analytic>Decentered) + 2x2 crossover + reactivity bars.
Run with fslpython. Args: <STD_brain> <H2_sig_t_2mm> <roi_dir> <out_png>"""
import sys, os, numpy as np, nibabel as nib, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import gridspec
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize

STD, STAT, ROI, OUT = sys.argv[1:5]
ANALYTIC="#c0392b"; DECENT="#2471a3"

bg  = nib.as_closest_canonical(nib.load(STD))     # RAS: x=L->R, y=P->A, z=I->S
st  = nib.as_closest_canonical(nib.load(STAT))
B, S = bg.get_fdata(), st.get_fdata()
aff = bg.affine
z2k = lambda z:int(round((z-aff[2,3])/aff[2,2]))
ZMM = [-12,-4,4,12,20,28]; ks=[z2k(z) for z in ZMM]

# crop to brain bbox (across shown slices) for tight panels
mask = B>0
xs=np.where(mask.any(axis=(1,2)))[0]; ys=np.where(mask.any(axis=(0,2)))[0]
x0,x1=xs.min(),xs.max(); y0,y1=ys.min(),ys.max()

warm = LinearSegmentedColormap.from_list("warm",["#7a0403","#e8000b","#ff8a00","#ffef5c"])
vmin,vmax = 2.3, float(np.nanmax(S))

fig = plt.figure(figsize=(7.2,4.85))
gs = gridspec.GridSpec(2,1,height_ratios=[0.80,1.0],hspace=0.30)

# ---- Panel A: montage ----
gtop = gridspec.GridSpecFromSubplotSpec(1,len(ks)+1,subplot_spec=gs[0],
        width_ratios=[1]*len(ks)+[0.07],wspace=0.04)
for i,k in enumerate(ks):
    ax=fig.add_subplot(gtop[i])
    bs=B[x0:x1,y0:y1,k].T; ss=S[x0:x1,y0:y1,k].T
    ax.imshow(bs,origin="lower",cmap="gray",aspect="equal",
              vmin=np.percentile(B[mask],2),vmax=np.percentile(B[mask],98))
    ov=np.ma.masked_less(ss,0.001)
    ax.imshow(ov,origin="lower",cmap=warm,vmin=vmin,vmax=vmax,aspect="equal")
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values(): sp.set_visible(False)
    ax.set_title(f"z = {ZMM[i]}",fontsize=8,pad=2)
    if i==0: ax.text(0.02,0.5,"L",transform=ax.transAxes,fontsize=8,va="center",ha="left",color="w")
    if i==0: ax.text(0.98,0.5,"R",transform=ax.transAxes,fontsize=8,va="center",ha="right",color="w")
cax=fig.add_subplot(gtop[-1])
cb=fig.colorbar(ScalarMappable(norm=Normalize(vmin,vmax),cmap=warm),cax=cax)
cb.set_label("t  (Analytic > Decentered)",fontsize=8); cb.ax.tick_params(labelsize=7)
fig.text(0.5,0.97,"A   Mode × content interaction: Analytic > Decentered reactivity",
         ha="center",fontsize=10,fontweight="bold")

# ---- data for B/C ----
g=lambda n:np.array([float(x) for x in open(os.path.join(ROI,n+".txt")).read().split()])
c5,c6,c7,c8,c3,c4=[g("H2roi_c%d"%i) for i in (5,6,7,8,3,4)]
n=len(c5); se=lambda v:v.std(ddof=1)/np.sqrt(n)

# Panel B: 2x2 crossover
axB=fig.add_subplot(gs[1].subgridspec(1,2,wspace=0.42)[0])
xs2=[0,1]
axB.errorbar(xs2,[c5.mean(),c6.mean()],yerr=[se(c5),se(c6)],marker="o",lw=2.2,capsize=4,color=DECENT,label="Decentered")
axB.errorbar(xs2,[c7.mean(),c8.mean()],yerr=[se(c7),se(c8)],marker="s",lw=2.2,capsize=4,color=ANALYTIC,label="Analytic")
axB.set_xticks(xs2); axB.set_xticklabels(["Neutral","Suicide"],fontsize=9)
axB.set_ylabel("Activation in H2 region (a.u.)",fontsize=9)
axB.set_title("B   Condition means",fontsize=10,fontweight="bold",loc="left")
axB.legend(frameon=False,fontsize=8,title="Frame",title_fontsize=8)
axB.spines[["top","right"]].set_visible(False); axB.tick_params(labelsize=8)

# Panel C: reactivity bars
axC=fig.add_subplot(gs[1].subgridspec(1,2,wspace=0.42)[1])
axC.bar([0,1],[c3.mean(),c4.mean()],yerr=[se(c3),se(c4)],capsize=5,width=.62,
        color=[DECENT,ANALYTIC],alpha=.9)
axC.axhline(0,color="k",lw=.8)
axC.set_xticks([0,1]); axC.set_xticklabels(["Decentered","Analytic"],fontsize=9)
axC.set_ylabel("Reactivity (Suicide − Neutral)",fontsize=9)
axC.set_title("C   Reactivity by frame",fontsize=10,fontweight="bold",loc="left")
axC.spines[["top","right"]].set_visible(False); axC.tick_params(labelsize=8)

fig.savefig(OUT,dpi=400,bbox_inches="tight")
print("SAVED",OUT,"| montage z=",ZMM,"| vmax=%.2f"%vmax,"| n=",n)
