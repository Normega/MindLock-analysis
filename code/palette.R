#!/usr/bin/env Rscript
# =============================================================================
# palette.R — the project's reserved colour mapping. Sourced by every figure
# script so the rule is defined once and cannot drift.
#
#   source(file.path(Sys.getenv("MINDLOCK_ROOT"), "code", "palette.R"))
#
# THE RULE
#
#   Hue encodes COGNITIVE MODE and nothing else, in every figure in this project:
#       Analytic   = MODE_BLUE    (#1E90FF)
#       Decentered = MODE_ORANGE  (#FF8C00)
#
#   Every other distinction is carried by POSITION (x-axis, facet) or, where a
#   second visual channel is genuinely needed, by a NEUTRAL LIGHTNESS contrast.
#   Emphasis (a primary specification, a chosen k, an a priori substate) is
#   carried by WEIGHT and DARKNESS, never by a different hue.
#
# WHY
#
#   Mode is the contrast the study is about — H2, H4 and H5 are all mode effects.
#   Blue/orange previously meant congruency, content and mode in different panels,
#   so a reader who learned the mapping from one figure would misread the next.
#
#   Adding a third and fourth hue was tested and rejected: no four-hue set clears
#   colour-vision-deficiency separation reliably. The best candidate (purple/teal)
#   reaches only dE 6.2 against orange under tritanopia; blue/orange clears at
#   dE 30. Position is free; hue is not.
#
# THE ONE EXCEPTION
#
#   Statistical brain maps use a hot/cool scale for the SIGN of an effect. That is
#   a different semantic — direction, not condition — and forcing it into the mode
#   palette would be worse. The hexes below are deliberately not the mode hues.
# =============================================================================

## ---- reserved: cognitive mode ----------------------------------------------
MODE_BLUE   <- "#1E90FF"   # Analytic    (dodgerblue, matches C2)
MODE_ORANGE <- "#FF8C00"   # Decentered  (darkorange, matches C2)
MODE_PAL    <- c(Analytic = MODE_BLUE, Decentered = MODE_ORANGE)

## ---- neutrals: everything that is not mode ---------------------------------
NEUTRAL_LO  <- "#9A9891"   # lighter of a lightness pair
NEUTRAL_HI  <- "#4A4844"   # darker of a lightness pair
NEUTRAL_PT  <- "#7E7C76"   # data points carrying no condition
NEUTRAL_FIT <- "#33322F"   # regression fits, trend lines
CONTEXT     <- "#C9C8C2"   # de-emphasised / background series

## ---- emphasis: weight and darkness, not hue --------------------------------
EMPH        <- "#1A1917"   # the highlighted element (primary spec, chosen k)
EMPH_SIZE   <- 3.4         # vs ~2.4 for context marks
EMPH_LWD    <- 1.1         # vs ~0.7 for context lines

## ---- statistical maps: sign of effect (the documented exception) ------------
MAP_POS     <- "#D6453D"   # positive / greater — warm, distinct from MODE_ORANGE
MAP_NEG     <- "#3F8EA8"   # negative / lesser  — cool, distinct from MODE_BLUE
MAP_POS_LO  <- "#F2C0BC"   # light ends, for continuous overlays
MAP_NEG_LO  <- "#BEDCE6"

## ---- chrome ----------------------------------------------------------------
SURF   <- "#FCFCFB"   # panel surface
INK    <- "#0B0B0B"
INK2   <- "#52514E"
MUTED  <- "#898781"
GRID   <- "#E1E0D9"
AXIS   <- "#C3C2B7"
BRAIN  <- "#DCDBD6"   # greyscale template high end (background is left WHITE,
                      # not black — see theme_brain())

## ---- shared themes ---------------------------------------------------------
theme_ml <- function(base = 11) {
  ggplot2::theme_minimal(base_size = base, base_family = "sans") +
    ggplot2::theme(
      plot.background   = ggplot2::element_rect(fill = SURF, colour = NA),
      panel.background  = ggplot2::element_rect(fill = SURF, colour = NA),
      panel.grid.minor  = ggplot2::element_blank(),
      panel.grid.major  = ggplot2::element_line(colour = GRID, linewidth = 0.3),
      axis.line   = ggplot2::element_line(colour = AXIS, linewidth = 0.3),
      axis.ticks  = ggplot2::element_line(colour = AXIS, linewidth = 0.3),
      axis.text   = ggplot2::element_text(colour = INK2),
      axis.title  = ggplot2::element_text(colour = INK2),
      strip.text  = ggplot2::element_text(colour = INK, face = "bold", size = base - 2),
      plot.title    = ggplot2::element_text(colour = INK, face = "bold", size = base + 1),
      plot.subtitle = ggplot2::element_text(colour = INK2, size = base - 1.5, lineheight = 1.15),
      plot.caption  = ggplot2::element_text(colour = MUTED, size = base - 3, hjust = 0),
      legend.title  = ggplot2::element_blank(),
      legend.position = "top",
      legend.justification = "left")
}

# For brain panels: no axes, no grid, WHITE ground (out-of-brain voxels are set to
# NA by the caller so they take the panel fill rather than rendering as black).
theme_brain <- function(base = 11) {
  ggplot2::theme_void(base_family = "sans") +
    ggplot2::theme(
      plot.background  = ggplot2::element_rect(fill = SURF, colour = NA),
      panel.background = ggplot2::element_rect(fill = SURF, colour = NA),
      strip.text    = ggplot2::element_text(colour = INK2, size = base - 2),
      plot.title    = ggplot2::element_text(colour = INK, face = "bold", size = base + 1),
      plot.subtitle = ggplot2::element_text(colour = INK2, size = base - 1.5, lineheight = 1.15),
      plot.caption  = ggplot2::element_text(colour = MUTED, size = base - 3, hjust = 0),
      legend.position = "none")
}
