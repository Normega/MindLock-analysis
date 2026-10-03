# =============================================================================
# C2_Process_and_plot_behavioral_data.R
# Reads BehavioralProcessed.csv, plots behavioral outcomes, exports tables
# =============================================================================

rm(list = ls())

# ── Settings ─────────────────────────────────────────────────────────────────

# Repository root. MINDLOCK_ROOT has the SAME meaning as in code/config.sh:
# the analysis root containing fmriprep/, FSL/ and the repo/ subtree, so the
# repository is $MINDLOCK_ROOT/repo. On Linux one variable suffices:
#   export MINDLOCK_ROOT=/media/normega/BigStore/Mindlock
# On Windows, where the repo is on a different volume, set MINDLOCK_REPO:
#   MINDLOCK_REPO="I:/Shared drives/MindLock/repo2/repo"
# Treat an empty value as unset — Sys.getenv(unset=) only covers truly-absent
# variables, but `VAR= cmd` and cleared shell vars yield "".
getenv_or <- function(name, default) {
  v <- Sys.getenv(name)
  if (nzchar(v)) v else default
}

mindlock_root <- Sys.getenv("MINDLOCK_ROOT")

main_dir <- getenv_or("MINDLOCK_REPO", if (nzchar(mindlock_root))
  file.path(mindlock_root, "repo") else "I:/Shared drives/MindLock/repo2/repo")

if (!dir.exists(main_dir)) {
  stop("Repository root not found: ", main_dir,
       "\nSet MINDLOCK_REPO, or MINDLOCK_ROOT with a repo/ subdirectory.")
}

wd        <- file.path(main_dir, "Data")
rcode_d   <- file.path(main_dir, "Rcode")
figures_d <- file.path(main_dir, "Figures")
tables_d  <- file.path(main_dir, "Tables")

dir.create(figures_d, showWarnings = FALSE, recursive = TRUE)
dir.create(tables_d,  showWarnings = FALSE, recursive = TRUE)

ph <- 1000   # plot height (px)
pw <- 1000   # plot width  (px)

# ── Packages ──────────────────────────────────────────────────────────────────

packages <- c(
  "ggplot2", "ggforce", "ggpubr", "ggdist", "ggsignif",
  "emmeans",
  "data.table",
  "tidyverse",
  "lme4", "lmerTest",
  "sjPlot", "modelsummary"
)
new_packages <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
if (length(new_packages)) install.packages(new_packages)
options(readr.show_col_types = FALSE)
for (thispack in packages) {
  library(thispack, character.only = TRUE, quietly = TRUE, verbose = FALSE)
}

source(file.path(rcode_d, "plot_sina_bar.R"))

# ── Load data ─────────────────────────────────────────────────────────────────

data <- fread(file.path(wd, "BehavioralProcessed.csv"))

# Defensive guard: forward-fill flanker frame/content if C1 hasn't been re-run
if (any(is.na(data$frame) | data$frame == "NaN")) {
  message("NOTE: filling missing frame/content — re-run C1 to fix the source CSV.")
  data <- data %>%
    dplyr::mutate(
      frame   = dplyr::na_if(as.character(frame),   "NaN"),
      content = dplyr::na_if(as.character(content), "NaN")
    ) %>%
    dplyr::arrange(subid, run, onset) %>%
    tidyr::fill(frame, content, .direction = "down")
}

# ── Factors ───────────────────────────────────────────────────────────────────

data$content <- factor(data$content, levels = c("N", "S"),
                       labels = c("Neutral", "Suicide"))
data$frame   <- factor(data$frame, levels = c("Judge", "Sense"),
                       labels = c("Analytic", "Decentered"))

# ── Palette ───────────────────────────────────────────────────────────────────
# RESERVED MAPPING. Hue encodes COGNITIVE MODE and nothing else, in every figure
# in this project (behavioural and imaging alike), so that a reader who learns the
# mapping once never has to relearn it:
#
#     Analytic   = MODE_BLUE
#     Decentered = MODE_ORANGE
#
# Every other factor is encoded by POSITION (x-axis or facet), or where a second
# visual channel is genuinely needed, by a neutral lightness contrast. Adding a
# third and fourth hue was tested and rejected: no four-hue set clears
# colour-vision-deficiency separation reliably, and the best candidate
# (purple/teal) sits at dE 6.2 under tritanopia against orange. Two hues clear it
# at dE 30. Position is free; hue is not.
MODE_BLUE   <- "#1E90FF"   # dodgerblue  — Analytic
MODE_ORANGE <- "#FF8C00"   # darkorange  — Decentered
NEUTRAL_LO  <- "#9A9891"   # neutral lightness pair, for non-mode factors
NEUTRAL_HI  <- "#4A4844"

MODE_PAL <- c(Analytic = MODE_BLUE, Decentered = MODE_ORANGE)

# ── Subset data frames (used in both figures and models) ──────────────────────

data_gen       <- data %>%
  dplyr::filter(trial_type == "Generation") %>%
  dplyr::select(subid, frame, content, duration)

data_imgrating <- data %>%
  dplyr::filter(trial_type == "ImgRating") %>%
  dplyr::select(subid, frame, content, imgrating)

data_affrating <- data %>%
  dplyr::filter(trial_type == "AffRating") %>%
  dplyr::select(subid, frame, content, afrating)

data_flanker   <- data %>%
  dplyr::filter(trial_type == "FlankerTrial",
                !is.na(ACC), !is.na(RT)) %>%
  dplyr::select(subid, cuevalidity, RT, ACC, frame, content)

data_ratings   <- data %>%
  dplyr::filter(!is.na(imgrating), !is.na(afrating))

# =============================================================================
# FIGURES
# =============================================================================

# ── Generation duration ───────────────────────────────────────────────────────

p1 <- plot_sina_bar(data_gen, "duration",
                    y_range = c(1, 30),
                    "Time to Generate Image (s)")
graphics.off()
ggsave(file.path(figures_d, "Generation_Duration.pdf"), p1$plot,
       device = cairo_pdf(), units = "px", height = ph, width = pw)

# ── Vividness rating ──────────────────────────────────────────────────────────

p2 <- plot_sina_bar(data_imgrating, "imgrating", "Vividness Rating")
graphics.off()
ggsave(file.path(figures_d, "Vividness_Rating.pdf"), p2$plot,
       device = cairo_pdf(), units = "px", height = ph, width = pw)

# ── Distress rating ───────────────────────────────────────────────────────────

p3 <- plot_sina_bar(data_affrating, "afrating", "Distress Rating")
graphics.off()
ggsave(file.path(figures_d, "Distress_Rating.pdf"), p3$plot,
       device = cairo_pdf(), units = "px", height = ph, width = pw)

# ── Flanker RT distribution ───────────────────────────────────────────────────

p4 <- plot_sina_bar(data_flanker, "RT",
                    "Flanker Reaction Time (ms)", y_range = c(500, 1500))
graphics.off()
ggsave(file.path(figures_d, "Flanker_RT.pdf"), p4$plot,
       device = cairo_pdf(), units = "px", height = ph, width = pw)

p_flanker_rt <- ggplot(data_flanker,
                       aes(cuevalidity, RT, fill = cuevalidity)) +
  # congruency is already encoded on the x-axis; hue is reserved for mode, so
  # this uses a neutral lightness pair rather than the mode colours
  scale_fill_manual(values  = c(NEUTRAL_LO, NEUTRAL_HI)) +
  scale_color_manual(values = c(NEUTRAL_LO, NEUTRAL_HI)) +
  ggdist::stat_halfeye(position = "dodge", adjust = .5, width = .6,
                       justification = -.2, .width = 0,
                       point_colour = NA, alpha = .5) +
  geom_boxplot(outlier.shape = NA) +
  geom_sina(alpha = .4, size = 1.5, maxwidth = .7) +
  theme_pubr() +
  labs(y = "RT (ms)", x = "Congruency", fill = "Congruency")
ggsave(file.path(figures_d, "Flanker_RT_distribution.pdf"),
       p_flanker_rt, device = cairo_pdf())

# ── Flanker accuracy ──────────────────────────────────────────────────────────

accsummary <- data_flanker %>%
  dplyr::group_by(subid, cuevalidity) %>%
  dplyr::summarise(acc = mean(ACC), .groups = "drop")

p_flanker_acc <- ggplot(accsummary, aes(cuevalidity, acc, fill = cuevalidity)) +
  # neutral, as above — congruency is not mode
  scale_fill_manual(values = c(NEUTRAL_LO, NEUTRAL_HI)) +
  geom_boxplot() +
  theme_pubr() +
  labs(y = "Accuracy", x = "Congruency", fill = "Congruency")
ggsave(file.path(figures_d, "Flanker_Accuracy.pdf"),
       p_flanker_acc, device = cairo_pdf())

# ── Ratings relationship ──────────────────────────────────────────────────────

p_ratings <- ggplot(data, aes(imgrating, afrating)) +
  geom_point(alpha = .3) +
  geom_smooth(method = "lm") +
  facet_grid(frame ~ content) +
  theme_pubr() +
  labs(x = "Vividness", y = "Distress")
ggsave(file.path(figures_d, "Ratings_Relationship.pdf"),
       p_ratings, device = cairo_pdf(), width = 8, height = 6)

# ── Vividness × Content → Distress ───────────────────────────────────────────

# Content moves to a facet and mode takes the hue, replacing the previous
# content-coloured version. This shows the full 2x2 rather than a marginal view:
# in Neutral the two modes diverge, in Suicide both rise but Analytic rises
# faster — the behavioural analogue of H2, invisible in either margin alone.
p_ratings_2x2 <- ggplot(data_ratings,
                        aes(imgrating, afrating,
                            colour = frame, fill = frame)) +
  geom_jitter(width = 0.2, height = 0.2, alpha = .12, size = .9) +
  geom_smooth(method = "lm", se = TRUE, linewidth = 1) +
  scale_colour_manual(values = MODE_PAL) +
  scale_fill_manual(values   = MODE_PAL) +
  facet_wrap(~ content) +
  theme_pubr() +
  theme(strip.text = element_text(face = "bold")) +
  labs(x      = "Vividness",
       y      = "Distress",
       colour = "Frame",
       fill   = "Frame",
       title  = "Distress by vividness and frame")
ggsave(file.path(figures_d, "Ratings_Vividness_2x2.pdf"),
       p_ratings_2x2, device = cairo_pdf(), units = "px", height = ph, width = pw)

# ── Vividness × Frame → Distress ─────────────────────────────────────────────

p_ratings_frame <- ggplot(data_ratings,
                          aes(imgrating, afrating,
                              colour = frame, fill = frame)) +
  geom_jitter(width = 0.2, height = 0.2, alpha = .2, size = 1) +
  geom_smooth(method = "lm", se = TRUE) +
  scale_colour_manual(values = MODE_PAL) +
  scale_fill_manual(values   = MODE_PAL) +
  theme_pubr() +
  labs(x      = "Vividness",
       y      = "Distress",
       colour = "Frame",
       fill   = "Frame",
       title  = "Vividness × Frame on Distress")
ggsave(file.path(figures_d, "Ratings_Vividness_x_Frame.pdf"),
       p_ratings_frame, device = cairo_pdf(), units = "px", height = ph, width = pw)


# =============================================================================
# MODELS
# =============================================================================

# ── Generation duration ───────────────────────────────────────────────────────

m_gen      <- lmerTest::lmer(duration ~ frame * content + (1 | subid), data = data_gen)
m_gen_add  <- lmerTest::lmer(duration ~ frame + content + (1 | subid), data = data_gen)
m_gen_null <- lmerTest::lmer(duration ~ 1                + (1 | subid), data = data_gen)

# ── Vividness rating ──────────────────────────────────────────────────────────

m_img      <- lmerTest::lmer(imgrating ~ frame * content + (1 | subid), data = data_imgrating)
m_img_add  <- lmerTest::lmer(imgrating ~ frame + content + (1 | subid), data = data_imgrating)

# ── Distress rating ───────────────────────────────────────────────────────────

m_aff      <- lmerTest::lmer(afrating ~ frame * content + (1 | subid), data = data_affrating)
m_aff_add  <- lmerTest::lmer(afrating ~ frame + content + (1 | subid), data = data_affrating)

# ── Flanker RT ────────────────────────────────────────────────────────────────

m_rt       <- lmerTest::lmer(RT ~ cuevalidity                   + (1 | subid), data = data_flanker)
m_rt_frame <- lmerTest::lmer(RT ~ cuevalidity * frame           + (1 | subid), data = data_flanker)
m_rt_int   <- lmerTest::lmer(RT ~ cuevalidity * frame * content + (1 | subid), data = data_flanker)

# ── Flanker ACC ───────────────────────────────────────────────────────────────

m_acc      <- lmerTest::lmer(ACC ~ cuevalidity                   + (1 | subid), data = data_flanker)
m_acc_int  <- lmerTest::lmer(ACC ~ cuevalidity * frame * content + (1 | subid), data = data_flanker)

# ── Vividness → Distress ─────────────────────────────────────────────────────

m_ratings     <- lmerTest::lmer(afrating ~ imgrating                   + (1 | subid), data = data_ratings)
m_ratings_int <- lmerTest::lmer(afrating ~ imgrating * frame * content + (1 | subid), data = data_ratings)

cat("\n--- Ratings model comparison ---\n")
print(anova(m_ratings, m_ratings_int))


# =============================================================================
# TABLES
# tab_model() returns an sjTable object whose $page.complete field contains
# the full HTML. Writing that directly is more reliable than the file= argument.
# =============================================================================

save_table <- function(tab, filename) {
  cat(tab$page.complete, file = file.path(tables_d, filename))
  cat(sprintf("  Saved: %s\n", filename))
}

# ── Table 1: Imagery ratings (generation duration, vividness, distress) ──────

t1 <- tab_model(
  m_gen, m_gen_add,
  m_img, m_img_add,
  m_aff, m_aff_add,
  dv.labels = c(
    "Gen Duration (interaction)", "Gen Duration (additive)",
    "Vividness (interaction)",    "Vividness (additive)",
    "Distress (interaction)",     "Distress (additive)"
  ),
  pred.labels = c(
    "(Intercept)"                    = "Intercept",
    "frameDecentered"                = "Frame: Decentered",
    "contentSuicide"                 = "Content: Suicide",
    "frameDecentered:contentSuicide" = "Frame × Content"
  ),
  title = "Table 1. Mixed-Effects Models: Imagery Ratings"
)
save_table(t1, "Table1_Imagery_Ratings.html")

# ── Table 2: Flanker RT ───────────────────────────────────────────────────────

t2 <- tab_model(
  m_rt, m_rt_frame, m_rt_int,
  dv.labels = c(
    "RT (congruency only)",
    "RT (congruency × frame)",
    "RT (full interaction)"
  ),
  pred.labels = c(
    "(Intercept)"                                      = "Intercept",
    "cuevalidityIncong"                                = "Congruency: Incongruent",
    "frameDecentered"                                  = "Frame: Decentered",
    "contentSuicide"                                   = "Content: Suicide",
    "cuevalidityIncong:frameDecentered"                = "Congruency × Frame",
    "cuevalidityIncong:contentSuicide"                 = "Congruency × Content",
    "frameDecentered:contentSuicide"                   = "Frame × Content",
    "cuevalidityIncong:frameDecentered:contentSuicide" = "Congruency × Frame × Content"
  ),
  title = "Table 2. Flanker Reaction Time Models"
)
save_table(t2, "Table2_Flanker_RT.html")

# ── Table 3: Flanker ACC ─────────────────────────────────────────────────────

t3 <- tab_model(
  m_acc, m_acc_int,
  dv.labels = c("ACC (congruency only)", "ACC (full interaction)"),
  title = "Table 3. Flanker Accuracy Models"
)
save_table(t3, "Table3_Flanker_ACC.html")

# ── Table 4: Ratings relationship ────────────────────────────────────────────

t4 <- tab_model(
  m_ratings, m_ratings_int,
  show.est = FALSE, show.std = TRUE,
  dv.labels   = c("Distress (vividness only)", "Distress (full interaction)"),
  pred.labels = c(
    "imgrating"                                = "Vividness",
    "frameDecentered"                          = "Frame: Decentered",
    "contentSuicide"                           = "Content: Suicide",
    "imgrating:frameDecentered"                = "Vividness × Frame",
    "imgrating:contentSuicide"                 = "Vividness × Content",
    "frameDecentered:contentSuicide"           = "Frame × Content",
    "imgrating:frameDecentered:contentSuicide" = "Vividness × Frame × Content"
  ),
  title = "Table 4. Vividness Predicting Distress"
)
save_table(t4, "Table4_Ratings_Relationship.html")

# ── emmeans: key contrasts ────────────────────────────────────────────────────

cat("\n--- Vividness: frame x content emmeans ---\n")
print(emmeans(m_img, ~ frame * content))
print(pairs(emmeans(m_img, ~ content | frame)))

cat("\n--- Distress: frame x content emmeans ---\n")
print(emmeans(m_aff, ~ frame * content))
print(pairs(emmeans(m_aff, ~ content | frame)))

cat("\n--- Flanker RT: congruency x frame emmeans ---\n")
print(emmeans(m_rt_frame, ~ cuevalidity * frame))

cat(sprintf("\nFigures saved to: %s\n", figures_d))
cat(sprintf("Tables saved to:  %s\n", tables_d))