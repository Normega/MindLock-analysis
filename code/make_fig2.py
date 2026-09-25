#!/usr/bin/env python
"""Figure 2 (H1): dual-direction axial montage, Suicide vs. Neutral imagery.

Colourbars sit HORIZONTALLY under the montage — the previous side-by-side vertical
pair collided (cb1's label was drawn underneath cb2).

Args: <STD> <pos_t> <neg_t> <out>
"""
import sys, numpy as np, nibabel as nib, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib import gridspec
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.cm import ScalarMappable

STD, POS, NEG, OUT = sys.argv[1:5]
warm = LinearSegmentedColormap.from_list("warm", ["#7a0403", "#e8000b", "#ff8a00", "#ffef5c"])
cool = LinearSegmentedColormap.from_list("cool", ["#08306b", "#2171b5", "#6baed6", "#c6dbef"])

bg = nib.as_closest_canonical(nib.load(STD))
P = nib.as_closest_canonical(nib.load(POS))
N = nib.as_closest_canonical(nib.load(NEG))
B, Pd, Nd = bg.get_fdata(), P.get_fdata(), N.get_fdata()
aff = bg.affine

# requested slice positions snap to the nearest acquired slice; label the TRUE z
z2k = lambda z: int(round((z - aff[2, 3]) / aff[2, 2]))
ZREQ = [-8, 4, 16, 28, 40, 52]
ks = [z2k(z) for z in ZREQ]
ZTRUE = [aff[2, 3] + k * aff[2, 2] for k in ks]

m = B > 0
xs = np.where(m.any((1, 2)))[0]; ys = np.where(m.any((0, 2)))[0]
x0, x1, y0, y1 = xs.min(), xs.max(), ys.min(), ys.max()
lo, hi = np.percentile(B[m], 2), np.percentile(B[m], 98)
vpos = (2.3, float(np.nanmax(Pd)))
vneg = (2.3, float(np.nanmax(Nd)))

fig = plt.figure(figsize=(7.6, 2.05))
outer = gridspec.GridSpec(2, 1, height_ratios=[1, 0.075], hspace=0.06)
top = gridspec.GridSpecFromSubplotSpec(1, len(ks), subplot_spec=outer[0], wspace=0.04)

for i, k in enumerate(ks):
    ax = fig.add_subplot(top[i])
    ax.imshow(B[x0:x1, y0:y1, k].T, origin="lower", cmap="gray", aspect="equal", vmin=lo, vmax=hi)
    ax.imshow(np.ma.masked_less(Pd[x0:x1, y0:y1, k].T, 0.001), origin="lower",
              cmap=warm, vmin=vpos[0], vmax=vpos[1], aspect="equal")
    ax.imshow(np.ma.masked_less(Nd[x0:x1, y0:y1, k].T, 0.001), origin="lower",
              cmap=cool, vmin=vneg[0], vmax=vneg[1], aspect="equal")
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_visible(False)
    ax.set_title(f"z = {ZTRUE[i]:.0f}", fontsize=8, pad=2)
    if i == 0:
        ax.text(0.02, 0.5, "L", transform=ax.transAxes, fontsize=8, va="center", color="w")
        ax.text(0.98, 0.5, "R", transform=ax.transAxes, fontsize=8, va="center", ha="right", color="w")

# horizontal colourbars, well separated, labels underneath
bot = gridspec.GridSpecFromSubplotSpec(1, 5, subplot_spec=outer[1],
                                       width_ratios=[0.30, 1, 0.42, 1, 0.30], wspace=0.25)
for cell, cmap, v, lab in ((1, warm, vpos, "Suicide > Neutral   (t)"),
                           (3, cool, vneg, "Neutral > Suicide   (t)")):
    cax = fig.add_subplot(bot[cell])
    cb = fig.colorbar(ScalarMappable(Normalize(*v), cmap), cax=cax, orientation="horizontal")
    cb.set_label(lab, fontsize=7.5, labelpad=2)
    cb.ax.tick_params(labelsize=6.5, length=2, pad=1)

fig.suptitle("H1   Imagery reactivity: Suicide vs. Neutral", fontsize=10, fontweight="bold", y=1.02)
fig.text(0.5, -0.16, "Whole-brain TFCE, permutation FWE $p_{corr}$ < .05 (5000 permutations); N = 55",
         ha="center", fontsize=6.5, style="italic")
fig.savefig(OUT, dpi=400, bbox_inches="tight")
print("SAVED", OUT, "| z =", [round(z) for z in ZTRUE],
      "| t range pos %.2f-%.2f neg %.2f-%.2f" % (vpos[0], vpos[1], vneg[0], vneg[1]))
