# MindLock — Figure manifest

All Variant A (primary) unless noted. **Figures 2–4 are the publication renders**
(Matplotlib + nibabel; `fsleyes` cannot render headless here — no OSMesa). The older
`slicer`/`overlay` montages are kept as analysis-grade references. Background =
tpl-MNI152NLin2009cAsym (the data's own space), resampled onto the stats grid; slice
titles report the TRUE z of the nearest acquired slice. Labels Harvard–Oxford.
Full cluster tables: `../group/clustertables_A.txt`.

## Reproducing the figures
```bash
bash code/prep_figdata.sh A          # rebuilds every derived input into figures/figdata/A/
FD=figures/figdata/A
fslpython code/make_fig2.py $FD/std_brain.nii.gz $FD/H1_pos_t.nii.gz $FD/H1_neg_t.nii.gz figures/Figure2_H1.png
fslpython code/make_fig3.py $FD/std_brain.nii.gz $FD/H2_sig_t.nii.gz $FD/roi figures/Figure3_H2.png
fslpython code/make_fig4.py $FD/std_brain.nii.gz $FD/react_mask_Anal.nii.gz $FD/rum_t.nii.gz \
                            $FD/roi repo/Data/scalesWithComposite.csv figures/Figure4_rumination.png
```
`figures/figdata/` holds the thresholded maps, ROI masks and per-subject extracts, so the
figures are rebuildable without re-running any group analysis. **Threshold gotcha:**
`fslmaths -thr 0.95` is *inclusive* and admits voxels at exactly p=.05 (it inflated H1+ to
3467 vox); `prep_figdata.sh` uses `-thr 0.9500001`, which reproduces the reported
3274 / 7211 / 13366 / 13472 counts exactly.

## Main text
| Fig | File | Content |
|----|------|---------|
| **1** | *(behavioral — component panels now in `repo/Figures/`, see its README)* | Vividness / Distress / distress–vividness coupling / Flanker RT (Analytic vs Decentered × Suicide vs Neutral) |
| **2** | `Figure2_H1.png` | H1 dual-direction montage: hot = Suicide>Neutral (3274 vox); cool = Neutral>Suicide (7211 vox) |
| **3** | `Figure3_H2.png` | Composite — **A** H2 interaction montage (Analytic>Decentered, 13366 vox); **B** 2×2 crossover; **C** reactivity-by-frame bars |
| **4** | `Figure4_rumination.png` | Composite — rumination slope (hot) inside analytic-reactivity territory (blue) + L-insula sphere scatter (r=+.33, boot CI [.06,.55], n=52) |

Superseded analysis-grade versions: `H1_SuicideVsNeutral.png`, `H2_AnalyticVsDecentered.png`,
`H2_interaction_plot.png`, `rumination_colocalization.png`, `rumination_scatter.png`.
`SimpleEffects_montage.png` is not yet folded into a publication figure — candidate for a
Figure 3D panel or a supplement figure.

*Note: Fig 1 is behavioral (PI-supplied); imaging figures are 2–4. Attentional-frame label = **Decentered** (not "Experiential").*

## Supplement
| Fig | File | Content |
|----|------|---------|
| **S1** | `AvsB_convergence.png` | A-vs-B convergence (H2): yellow=both, orange=A-only, red=B-only (Dice 0.76) |
| **S2** | `ROI_covariate_scatter.png` | ROI covariate scatterplots (3 panels): rumination/risk trends |
| **S3** | `covmap_{rrs,ffmq,risk}_interaction.png` | Covariate-on-interaction slope maps, uncorr p<.01, both dirs |
| **S4** | `covmap_{rrs,ffmq,risk}_{Anal,Dec}react.png` | Per-condition covariate slope maps (6), uncorr p<.01, both dirs |

## Final-figure plan — status
1. ~~**Consistent brain panels:** single template, fixed slice set, colorbars, L/R + z labels.~~ **DONE** for Figs 2–4.
2. ~~**Figure 3** as one composite: montage + crossover + reactivity bars.~~ **DONE** (simple-effect brains not yet folded in).
3. ~~**Figure 4** as one composite: co-localization brain + insula scatter.~~ **DONE** (inset zoom on the occipital SVC peak still outstanding).
4. **TODO** Colorblind-safe divergent scheme for the dual-direction map (Fig 2 currently red/blue —
   check under deuteranopia); unify fonts/sizes across all panels.
5. **TODO** Export sized to the target journal's column widths (currently 400 dpi, ~7.6–8.6 in wide).
6. **TODO** Supplement figures S1–S4 still analysis-grade — rebuild through the same Matplotlib path.
