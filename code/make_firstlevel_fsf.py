#!/usr/bin/env python3
"""
make_firstlevel_fsf.py

Emit a FEAT 6.00 first-level design.fsf for one MindLock run.

Input BOLD is fMRIPrep preprocessed (MNI152NLin2009cAsym). FEAT does spatial
smoothing + high-pass filtering + FILM prewhitening + GLM stats, but NOT motion
correction / BET / registration (fMRIPrep already did those). Confounds are
supplied as a separate confound-EV file so they don't inflate the numbered EVs.

Two model variants (see --variant):
  A  Generation (4) + Maintenance (4) modelled separately  [Maintenance = reactivity]
  B  Generation+Maintenance combined (4)                    [combined = reactivity]
Both share: Rating (1 nuisance) + Flanker x frame x congruency (4 exploratory).

Usage (called by run_firstlevel.sh):
  make_firstlevel_fsf.py --sub sub-001 --run run-1 --variant A \
      --bold <preproc_bold.nii.gz> --npts 555 \
      --evdir <evs/sub-001> --conf <confounds/sub-001/sub-001_run-1_confounds.txt> \
      --outdir <feat_out_no_ext> --fsldir <FSLDIR> \
      [--tr 0.8 --hpf 180 --smooth 6]
"""

import argparse, os, sys

# ── Model definitions ─────────────────────────────────────────────────────────
# Each EV: (label, ev_file_suffix). ev file = <evdir>/<sub>_<run>_<suffix>.txt
# Contrasts reference EVs by 1-based index into the variant's EV list.

VARIANTS = {
    "A": {
        "evs": [
            ("Gen_Sense_N",   "Gen_Sense_N"),
            ("Gen_Sense_S",   "Gen_Sense_S"),
            ("Gen_Judge_N",   "Gen_Judge_N"),
            ("Gen_Judge_S",   "Gen_Judge_S"),
            ("Maint_Sense_N", "Maint_Sense_N"),
            ("Maint_Sense_S", "Maint_Sense_S"),
            ("Maint_Judge_N", "Maint_Judge_N"),
            ("Maint_Judge_S", "Maint_Judge_S"),
            ("Rating",        "Rating"),
            ("Flk_Sense_Cong",   "Flk_Sense_Cong"),
            ("Flk_Sense_Incong", "Flk_Sense_Incong"),
            ("Flk_Judge_Cong",   "Flk_Judge_Cong"),
            ("Flk_Judge_Incong", "Flk_Judge_Incong"),
        ],
        # reactivity/main-effect contrasts live on Maintenance EVs 5..8
        "cons": [
            # name,                         {ev_index: weight}
            ("Maint_Suicide_vs_Neutral",    {5:-1, 6:+1, 7:-1, 8:+1}),  # H1 imagery main effect
            ("Maint_DecVsAnal_reactivity",  {5:-1, 6:+1, 7:+1, 8:-1}),  # H2 interaction
            ("Maint_Dec_reactivity",        {5:-1, 6:+1}),              # SS-SN
            ("Maint_Anal_reactivity",       {7:-1, 8:+1}),              # JS-JN
            ("Maint_Sense_N",               {5:+1}),
            ("Maint_Sense_S",               {6:+1}),
            ("Maint_Judge_N",               {7:+1}),
            ("Maint_Judge_S",               {8:+1}),
            ("Gen_Suicide_vs_Neutral",      {1:-1, 2:+1, 3:-1, 4:+1}),  # generation main effect
            ("Gen_DecVsAnal_reactivity",    {1:-1, 2:+1, 3:+1, 4:-1}),
            ("Flk_DecVsAnal",               {10:+1, 11:+1, 12:-1, 13:-1}),  # mode carryover
            ("Flk_Incong_vs_Cong",          {10:-1, 11:+1, 12:-1, 13:+1}),  # interference
            ("Flk_mode_x_congruency",       {10:+1, 11:-1, 12:-1, 13:+1}),
        ],
    },
    "B": {
        "evs": [
            ("GenMaint_Sense_N", "GenMaint_Sense_N"),
            ("GenMaint_Sense_S", "GenMaint_Sense_S"),
            ("GenMaint_Judge_N", "GenMaint_Judge_N"),
            ("GenMaint_Judge_S", "GenMaint_Judge_S"),
            ("Rating",           "Rating"),
            ("Flk_Sense_Cong",   "Flk_Sense_Cong"),
            ("Flk_Sense_Incong", "Flk_Sense_Incong"),
            ("Flk_Judge_Cong",   "Flk_Judge_Cong"),
            ("Flk_Judge_Incong", "Flk_Judge_Incong"),
        ],
        "cons": [
            ("Block_Suicide_vs_Neutral",   {1:-1, 2:+1, 3:-1, 4:+1}),  # H1
            ("Block_DecVsAnal_reactivity", {1:-1, 2:+1, 3:+1, 4:-1}),  # H2
            ("Block_Dec_reactivity",       {1:-1, 2:+1}),
            ("Block_Anal_reactivity",      {3:-1, 4:+1}),
            ("Block_Sense_N",              {1:+1}),
            ("Block_Sense_S",              {2:+1}),
            ("Block_Judge_N",              {3:+1}),
            ("Block_Judge_S",              {4:+1}),
            ("Flk_DecVsAnal",              {6:+1, 7:+1, 8:-1, 9:-1}),
            ("Flk_Incong_vs_Cong",         {6:-1, 7:+1, 8:-1, 9:+1}),
            ("Flk_mode_x_congruency",      {6:+1, 7:-1, 8:-1, 9:+1}),
        ],
    },
}


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--sub", required=True)
    p.add_argument("--run", required=True)          # canonical, e.g. run-1
    p.add_argument("--variant", required=True, choices=["A", "B"])
    p.add_argument("--bold", required=True)
    p.add_argument("--npts", required=True, type=int)
    p.add_argument("--evdir", required=True)
    p.add_argument("--conf", required=True)
    p.add_argument("--outdir", required=True)        # FEAT appends .feat
    p.add_argument("--fsldir", required=True)
    p.add_argument("--tr", type=float, default=0.8)
    p.add_argument("--hpf", type=float, default=180.0)
    p.add_argument("--smooth", type=float, default=6.0)
    p.add_argument("--deriv", action="store_true",
                   help="add a temporal derivative to every task EV (model B). The "
                        "registered model has none, to match the original SPM design; "
                        "this exists to test whether a DELAYED response — the signature "
                        "of white-matter BOLD — is being under-fit by a canonical HRF. "
                        "Doubles the real EV count: FEAT orders real EVs as "
                        "EV1, dEV1, EV2, dEV2, ... so an orig weight w on EV i lands at "
                        "real column 2i-1, with 0 on its derivative at 2i.")
    a = p.parse_args()

    model = VARIANTS[a.variant]
    evs, cons = model["evs"], model["cons"]
    nev, ncon = len(evs), len(cons)
    tag = f"{a.sub}_{a.run}"
    std = os.path.join(a.fsldir, "data", "standard", "MNI152_T1_2mm_brain")

    L = []
    w = L.append
    w("# FEAT first-level design — MindLock (auto-generated)")
    w(f"# variant {a.variant}: {a.sub} {a.run}")
    w("set fmri(version) 6.00")
    w("set fmri(inmelodic) 0")
    w("set fmri(level) 1")
    w("set fmri(analysis) 3")            # prestats + stats (no poststats/reg)
    w("set fmri(relative_yn) 0")
    w("set fmri(help_yn) 1")
    w("set fmri(featwatcher_yn) 0")
    w("set fmri(sscleanup_yn) 0")
    w(f'set fmri(outputdir) "{a.outdir}"')
    w(f"set fmri(tr) {a.tr}")
    w(f"set fmri(npts) {a.npts}")
    w("set fmri(ndelete) 0")
    w("set fmri(tagfirst) 1")
    w("set fmri(multiple) 1")
    w("set fmri(inputtype) 2")
    w("set fmri(filtering_yn) 1")
    w("set fmri(brain_thresh) 10")
    w("set fmri(critical_z) 5.3")
    w("set fmri(noise) 0.66")
    w("set fmri(noisear) 0.34")
    w("set fmri(mc) 0")                  # fMRIPrep did motion correction
    w("set fmri(sh_yn) 0")
    w("set fmri(regunwarp_yn) 0")
    w("set fmri(gdc) \"\"")
    w("set fmri(dwell) 0.0")
    w("set fmri(te) 0.0")
    w("set fmri(signallossthresh) 10")
    w("set fmri(unwarp_dir) y-")
    w("set fmri(st) 0")                  # slice timing done by fMRIPrep
    w('set fmri(st_file) ""')
    w("set fmri(bet_yn) 0")              # use fMRIPrep mask, no BET
    w(f"set fmri(smooth) {a.smooth}")
    w("set fmri(norm_yn) 0")
    w("set fmri(perfsub_yn) 0")
    w("set fmri(temphp_yn) 1")
    w("set fmri(templp_yn) 0")
    w("set fmri(melodic_yn) 0")
    w("set fmri(stats_yn) 1")
    w("set fmri(prewhiten_yn) 1")
    w("set fmri(motionevs) 0")
    w('set fmri(motionevsbeta) ""')
    w('set fmri(scriptevsbeta) ""')
    w("set fmri(evs_vox) 0")
    w("set fmri(mixed_yn) 2")
    w("set fmri(maskthresh) 0")
    w("set fmri(randomisePermutations) 5000")
    w(f"set fmri(evs_orig) {nev}")
    # With derivatives FEAT builds 2 real EVs per orig EV; evs_real must say so or
    # feat_model silently builds a design that does not match the contrast matrix.
    w(f"set fmri(evs_real) {nev * 2 if a.deriv else nev}")
    w(f"set fmri(ncon_orig) {ncon}")
    w(f"set fmri(ncon_real) {ncon}")
    w("set fmri(nftests_orig) 0")
    w("set fmri(nftests_real) 0")
    w("set fmri(constcol) 0")
    # poststats off — group inference is done later via randomise/PALM
    w("set fmri(poststats_yn) 0")
    w("set fmri(threshmask) \"\"")
    w("set fmri(thresh) 3")              # cluster
    w("set fmri(prob_thresh) 0.05")
    w("set fmri(z_thresh) 3.1")
    w("set fmri(zdisplay) 0")
    w("set fmri(zmin) 2")
    w("set fmri(zmax) 8")
    w("set fmri(rendertype) 1")
    w("set fmri(bgimage) 1")
    # registration — OFF (data already in MNI); higher-level reg handled separately
    w("set fmri(reginitial_highres_yn) 0")
    w("set fmri(reghighres_yn) 0")
    w("set fmri(regstandard_yn) 0")
    w(f'set fmri(regstandard) "{std}"')
    w("set fmri(regstandard_res) 2")
    w("set fmri(regstandard_nonlinear_yn) 0")
    w("set fmri(paradigm_hp) %g" % a.hpf)
    w("set fmri(totalVoxels) 0")
    w("set fmri(ncopeinputs) 0")
    w(f'set feat_files(1) "{a.bold}"')
    w("set fmri(confoundevs) 1")
    w(f'set confoundev_files(1) "{a.conf}"')
    w('set fmri(alternative_mask) ""')
    w('set fmri(init_initial_highres) ""')
    w('set fmri(init_highres) ""')
    w('set fmri(init_standard) ""')
    w("set fmri(overwrite_yn) 0")

    # ── EVs ────────────────────────────────────────────────────────────────────
    for i, (label, suffix) in enumerate(evs, start=1):
        evfile = os.path.join(a.evdir, f"{tag}_{suffix}.txt")
        w(f'set fmri(evtitle{i}) "{label}"')
        w(f"set fmri(shape{i}) 3")        # custom 3-column
        w(f"set fmri(convolve{i}) 3")     # double-gamma HRF
        w(f"set fmri(convolve_phase{i}) 0")
        w(f"set fmri(tempfilt_yn{i}) 1")
        w(f"set fmri(deriv_yn{i}) {1 if a.deriv else 0}")   # registered model: 0, matches SPM
        w(f'set fmri(custom{i}) "{evfile}"')
        for j in range(0, nev + 1):        # orthogonalisation off
            w(f"set fmri(ortho{i}.{j}) 0")

    # ── Contrasts ──────────────────────────────────────────────────────────────
    # Without --deriv, real == orig and both blocks are identical (unchanged behaviour).
    # With --deriv, the real block spans 2*nev columns: the orig weight goes on the
    # main EV and its derivative gets 0, so the contrast still estimates the canonical
    # response while the derivative absorbs latency. Derivatives are modelled but never
    # contrasted — cope1 keeps exactly the meaning it has in the registered model.
    w('set fmri(con_mode_old) orig')
    w('set fmri(con_mode) orig')
    for space in ("real", "orig"):
        nreal = nev * 2 if (a.deriv and space == "real") else nev
        for c, (cname, weights) in enumerate(cons, start=1):
            w(f'set fmri(conpic_{space}.{c}) 1')
            w(f'set fmri(conname_{space}.{c}) "{cname}"')
            for col in range(1, nreal + 1):
                if a.deriv and space == "real":
                    # real columns alternate EV, dEV: odd -> orig EV (col+1)//2, even -> 0
                    val = 0 if col % 2 == 0 else weights.get((col + 1) // 2, 0)
                else:
                    val = weights.get(col, 0)
                w(f"set fmri(con_{space}{c}.{col}) {val}")
    # contrast masking (none)
    w("set fmri(conmask_zerothresh_yn) 0")
    for i in range(1, ncon + 1):
        for j in range(1, ncon + 1):
            if i != j:
                w(f"set fmri(conmask{i}_{j}) 0")
    w("set fmri(conmask1_1) 0")
    w('set fmri(alternative_example_func) ""')

    sys.stdout.write("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
