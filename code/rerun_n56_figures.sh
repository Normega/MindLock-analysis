#!/usr/bin/env bash
# rerun_n56_figures.sh — regenerate the manuscript's five display items at N=56.
#
# WHY NOT reproduce_R.sh --stage figures. That stage runs five scripts, but only TWO of
# them produce figures the manuscript actually uses. The authoritative mapping is in
# code/build_review_copy.sh:17-18:
#
#   Figure 1 -> Figure1_behavioural.png   make_fig1_behavioural.R   (stage 0, not 3)
#   Figure 2 -> Figure2_maineffects.png   make_fig2_maineffects.R   (NOT in stage 3)
#   Figure 3 -> Figure3_H2_A.png          make_fig3.R A             (NOT in stage 3)
#   Figure 4 -> Figure6_network.png       make_fig_network.R        (in stage 3)
#   Figure 5 -> H4_reversal.png           make_H4_figure.R          (in stage 3)
#
# Running the stage alone would leave Figures 2 and 3 at N=55 while every other number in
# the paper moved — and they would still exist and look correct, so nothing would flag it.
# Figure2_H1.png, Figure_frame.png and Figure5_reliability.png are regenerated too: they
# are not main-text figures under the current numbering but are referenced elsewhere.
# Figure4_rumination.png and Figure5_reliability.png are leftovers from an older numbering.
set -uo pipefail
cd /media/normega/BigStore/Mindlock
export MINDLOCK_ROOT=/media/normega/BigStore/Mindlock
export MINDLOCK_REPO=/media/normega/BigStore/Mindlock/repo
run() { # <label> <png> <cmd...>
  local lab="$1" png="$2"; shift 2
  local before=0; [ -f "$png" ] && before=$(stat -c %Y "$png")
  echo "##### $lab  $(date '+%F %T')"
  "$@" 2>&1 || { echo "##### FAILED: $lab"; return; }
  if [ -f "$png" ] && [ "$(stat -c %Y "$png")" -gt "$before" ]; then
    echo "   OK  $png rewritten ($(stat -c %s "$png") bytes)"
  else
    echo "   *** $png NOT UPDATED — script ran but wrote nothing ***"
  fi
}
run "make_fig1_behavioural.R"  figures/Figure1_behavioural.png Rscript code/make_fig1_behavioural.R
run "make_fig2_maineffects.R"  figures/Figure2_maineffects.png Rscript code/make_fig2_maineffects.R
run "make_fig3.R A"            figures/Figure3_H2_A.png        Rscript code/make_fig3.R A
run "make_fig3.R B"            figures/Figure3_H2_B.png        Rscript code/make_fig3.R B
run "make_fig_network.R"       figures/Figure6_network.png     Rscript code/make_fig_network.R
run "make_H4_figure.R"         figures/H4_reversal.png         Rscript code/make_H4_figure.R
run "make_fig2_h1.R"           figures/Figure2_H1.png          Rscript code/make_fig2_h1.R
run "make_fig_frame.R"         figures/Figure_frame.png        Rscript code/make_fig_frame.R
run "make_fig_reliability.R"   figures/Figure5_reliability.png Rscript code/make_fig_reliability.R
echo "##### FIGURES DONE $(date '+%F %T')"
