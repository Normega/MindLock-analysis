#!/usr/bin/env python
"""Figure 4 (exploratory): rumination -> greater analytic-mode reactivity.

Left  = rumination slope (hot) inside the independent analytic-reactivity territory (blue).
Right = per-subject scatter in the 6 mm L-insula sphere (H2 native peak, MNI -35,10,7).

Layout rebuilt: the colourbar now sits horizontally under the montage instead of
between the brains and the scatter, where its label collided with the y-axis.

Args: <STD> <react_mask> <rum_t> <roi_dir> <csv> <out>
"""
import sys, os, csv, numpy as np, nibabel as nib, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib import gridspec
from matplotlib.colors import LinearSegmentedColormap, Normalize, ListedColormap
from matplotlib.cm import ScalarMappable

STD, RMASK, RUM, ROI, CSV, OUT = sys.argv[1:7]
warm = LinearSegmentedColormap.from_list("warm", ["#7a0403", "#e8000b", "#ff8a00", "#ffef5c"])
blue = ListedColormap(["#5b8fc9"])

bg = nib.as_closest_canonical(nib.load(STD))
R = nib.as_closest_canonical(nib.load(RMASK))
U = nib.as_closest_canonical(nib.load(RUM))
B, Rd, Ud = bg.get_fdata(), R.get_fdata(), U.get_fdata()
aff = bg.affine

z2k = lambda z: int(round((z - aff[2, 3]) / aff[2, 2]))
ZREQ = [-10, -2, 6, 14]
ks = [z2k(z) for z in ZREQ]
ZTRUE = [aff[2, 3] + k * aff[2, 2] for k in ks]

m = B > 0
xs = np.where(m.any((1, 2)))[0]; ys = np.where(m.any((0, 2)))[0]
x0, x1, y0, y1 = xs.min(), xs.max(), ys.min(), ys.max()
lo, hi = np.percentile(B[m], 2), np.percentile(B[m], 98)
vr = (2.3, max(float(np.nanmax(Ud)), 4.0))

fig = plt.figure(figsize=(8.6, 2.15))
outer = gridspec.GridSpec(1, 2, width_ratios=[2.5, 1.15], wspace=0.30)

# ---- left: montage + horizontal colourbar underneath ----
left = gridspec.GridSpecFromSubplotSpec(2, len(ks), subplot_spec=outer[0],
                                        height_ratios=[1, 0.055], hspace=0.06, wspace=0.04)
for i, k in enumerate(ks):
    ax = fig.add_subplot(left[0, i])
    ax.imshow(B[x0:x1, y0:y1, k].T, origin="lower", cmap="gray", aspect="equal", vmin=lo, vmax=hi)
    ax.imshow(np.ma.masked_less(Rd[x0:x1, y0:y1, k].T, 0.5), origin="lower",
              cmap=blue, alpha=0.45, aspect="equal", vmin=0, vmax=1)
    ax.imshow(np.ma.masked_less(Ud[x0:x1, y0:y1, k].T, 0.001), origin="lower",
              cmap=warm, vmin=vr[0], vmax=vr[1], aspect="equal")
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_visible(False)
    ax.set_title(f"z = {ZTRUE[i]:.0f}", fontsize=8, pad=2)
    if i == 0:
        ax.text(0.02, 0.5, "L", transform=ax.transAxes, fontsize=8, va="center", color="w")
        ax.text(0.98, 0.5, "R", transform=ax.transAxes, fontsize=8, va="center", ha="right", color="w")
cax = fig.add_subplot(left[1, 1:3])
cb = fig.colorbar(ScalarMappable(Normalize(*vr), warm), cax=cax, orientation="horizontal")
cb.set_label("Rumination slope (t)", fontsize=7.5, labelpad=2)
cb.ax.tick_params(labelsize=6.5, length=2, pad=1)

# ---- right: scatter ----
ax2 = fig.add_subplot(outer[1])
subs = [l.strip() for l in open(os.path.join(ROI, "subjects.txt")) if l.strip()]
rows = {r["subid"]: r for r in csv.DictReader(open(CSV))}
sid = lambda s: str(int(s.split("-")[1]))

def rrs(s):
    r = rows.get(sid(s))
    try:
        return float(r["RRS_brooding"]) + float(r["RRS_reflection"])
    except Exception:
        return np.nan

rum = np.array([rrs(s) for s in subs])
y = np.array([float(v) for v in open(os.path.join(ROI, "sph1_c4.txt")).read().split()])
assert len(rum) == len(y), "subjects.txt and sph1_c4.txt length mismatch"
ok = ~np.isnan(rum)
x, yy = rum[ok], y[ok]
n = len(x)
r = float(np.corrcoef(x, yy)[0, 1])

# seeded bootstrap CI (matches the reliability analysis; reported in the title)
rng = np.random.default_rng(20260725)
bs = np.empty(10000)
for i in range(bs.size):
    idx = rng.integers(0, n, n)
    bs[i] = np.corrcoef(x[idx], yy[idx])[0, 1]
climb, clihi = np.percentile(bs[~np.isnan(bs)], [2.5, 97.5])

ax2.scatter(x, yy, s=30, c="#c0392b", alpha=.8, edgecolor="white", linewidth=.6, zorder=3)
b = np.polyfit(x, yy, 1)
xg = np.linspace(x.min(), x.max(), 60); yh = np.polyval(b, xg)
ax2.plot(xg, yh, color="#7b241c", lw=2.2, zorder=2)
s = np.sqrt(np.sum((yy - np.polyval(b, x)) ** 2) / (n - 2))
sxx = np.sum((x - x.mean()) ** 2)
ci = 1.96 * s * np.sqrt(1 / n + (xg - x.mean()) ** 2 / sxx)
ax2.fill_between(xg, yh - ci, yh + ci, color="#c0392b", alpha=.15, zorder=1)
ax2.axhline(0, color="gray", lw=.7, ls=":")
ax2.set_xlabel("Rumination (RRS-10 total)", fontsize=8.5)
ax2.set_ylabel("L-insula analytic reactivity\n(Suicide − Neutral, a.u.)", fontsize=8, labelpad=2)
ax2.set_title(f"r = {r:+.2f}  95% CI [{climb:.2f}, {clihi:.2f}]", fontsize=8.5, pad=4)
ax2.spines[["top", "right"]].set_visible(False)
ax2.tick_params(labelsize=7.5)

fig.suptitle("Rumination → greater analytic-mode reactivity (exploratory)",
             fontsize=10, fontweight="bold", y=1.04)
fig.text(0.5, -0.10,
         "blue = analytic-reactivity territory (independent, TFCE $p_{corr}$ < .05)  ·  hot = rumination slope, "
         "uncorrected p < .01;  occipital peak survives small-volume correction ($p_{corr}$ = .037).  n = %d" % n,
         ha="center", fontsize=6.3, style="italic")
fig.savefig(OUT, dpi=400, bbox_inches="tight")
print("SAVED", OUT, "| r=%+.3f  bootCI [%.2f, %.2f]  n=%d" % (r, climb, clihi, n),
      "| z =", [round(z) for z in ZTRUE])
