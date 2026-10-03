plot_sina_bar <- function(df,
                          y_var,
                          y_label     = "Disturbance Rating",
                          y_range     = c(1, 7),
                          pal         = NULL,
                          dodge_width = 0.7) {
  
  # ---- Validate -------------------------------------------------------
  stopifnot(is.data.frame(df))
  stopifnot(all(c("frame", "content", "subid", y_var) %in% names(df)))
  stopifnot(is.factor(df$frame), is.factor(df$content))
  
  # ---- Determine y range from data ------------------------------------
  data_min <- floor(min(df[[y_var]], na.rm = TRUE))
  data_max <- ceiling(max(df[[y_var]], na.rm = TRUE))
  y_range  <- c(min(y_range[1], data_min), max(y_range[2], data_max))
  
  # ---- Default palette ------------------------------------------------
  if (is.null(pal)) {
    lvls         <- levels(df$frame)
    default_cols <- c("dodgerblue", "darkorange", "forestgreen", "firebrick")
    pal          <- setNames(default_cols[seq_along(lvls)], lvls)
  }
  
  y_sym          <- rlang::sym(y_var)
  frame_levels   <- levels(df$frame)
  content_levels <- levels(df$content)
  n_frame        <- length(frame_levels)
  n_content      <- length(content_levels)
  
  # ---- Models ---------------------------------------------------------
  fml_lmer   <- as.formula(paste(y_var, "~ frame * content + (1 | subid)"))
  model_lmer <- lmerTest::lmer(fml_lmer, data = df)
  
  fml_lmer_simple   <- as.formula(paste(y_var, "~ frame + content + (1 | subid)"))
  model_lmer_simple <- lmerTest::lmer(fml_lmer_simple, data = df)
  
  fml_lm   <- as.formula(paste(y_var, "~ content"))
  model_lm <- setNames(
    lapply(frame_levels, function(lvl) {
      lm(fml_lm, data = df[df$frame == lvl, ])
    }),
    frame_levels
  )
  
  # ---- Extract p-values -----------------------------------------------
  p_to_stars <- function(p) {
    if      (p < 0.001) "***"
    else if (p < 0.01)  "**"
    else if (p < 0.05)  "*"
    else                "ns"
  }
  
  lmer_anova      <- anova(model_lmer)
  p_interaction   <- lmer_anova["frame:content", "Pr(>F)"]
  interaction_sig <- !is.na(p_interaction) && p_interaction < 0.05
  
  # ---- Compute bracket x-positions ------------------------------------
  # Anchoring tips at bar edges (centre +/- bar_half) keeps each
  # per-frame bracket within its own dodge lane and prevents overlap.
  # Each bracket is also assigned its own tier (y placeholder 1, 2, ...)
  # so they are vertically separated after repositioning.
  # ---- Hard-coded bracket x-positions (edit these directly) -----------
  # Centers for each frame-level sig_within bracket as a fraction of the
  # x-axis range [1, n_content].  0.25 = 25%, 0.75 = 75%.
  within_centers_frac <- c(0, 1)   # one entry per frame level
  between_width <- .3
  # Width of each sig_within bracket as a fraction of the x-axis range.
  within_width_frac   <- 0.40
  
  # Translate fractions to data coordinates (x-axis runs 1..n_content):
  x_range     <- n_content - 1
  within_ctrs <- 1 + within_centers_frac * x_range
  within_half <- within_width_frac * x_range / 2
  
  offsets <- setNames(
    seq(-dodge_width / 2, dodge_width / 2, length.out = n_frame),
    frame_levels
  )
  
  if (interaction_sig) {
    p_frame <- lmer_anova["frame", "Pr(>F)"]
    
    p_content_simple <- sapply(frame_levels, function(lvl) {
      anova(model_lm[[lvl]])["content", "Pr(>F)"]
    })
    
    # Per-frame brackets — separate tiers prevent vertical overlap.
    # x_label anchors the annotation at the content-axis centre so the star
    # appears centred regardless of the frame's dodge offset.
    sig_within <- lapply(seq_along(frame_levels), function(i) {
      lvl <- frame_levels[i]
      p   <- p_content_simple[lvl]
      if (is.na(p) || p >= 0.05) return(NULL)
      list(
        xmin  = within_ctrs[i] - within_half,
        xmax  = within_ctrs[i] + within_half,
        y     = 2,
        label = p_to_stars(p)
      )
    })
    sig_within  <- Filter(Negate(is.null), sig_within)
    sig_between <- list()
    
    if (!is.na(p_frame) && p_frame < 0.05) {
      sig_between <- list(list(
        xmin  = within_ctrs[1]       - within_half,
        xmax  = within_ctrs[n_frame] + within_half,
        y     = n_frame + 1,
        label = p_to_stars(p_frame)
      ))
    }
    
  } else {
    simple_anova <- anova(model_lmer_simple)
    p_frame      <- simple_anova["frame",   "Pr(>F)"]
    p_content    <- simple_anova["content", "Pr(>F)"]
    
    sig_within <- list()
    if (!is.na(p_content) && p_content < 0.05) {
      sig_within <- lapply(seq_along(frame_levels), function(i) {
        list(
          xmin  = within_ctrs[i] - within_half,
          xmax  = within_ctrs[i] + within_half,
          y     = 2,
          label = p_to_stars(p_content)
        )
      })
    }
    
    sig_between <- list()
    if (!is.na(p_frame) && p_frame < 0.05) {
      # One bracket per content level, spanning the two dodged frame bars
      sig_between <- lapply(seq_along(content_levels), function(j) {
        list(
          xmin  = j + offsets[frame_levels[1]],
          xmax  = j + offsets[frame_levels[n_frame]],
          y     = n_frame + 1,
          label = p_to_stars(p_frame)
        )
      })
    }
  }
  
  # ---- Base plot ------------------------------------------------------
  p <- ggplot(df, aes(x = content, y = !!y_sym, fill = frame)) +
    geom_sina(
      position = position_jitterdodge(jitter.width = 0.3, dodge.width = dodge_width),
      alpha = 0.15, size = 0.8, colour = "black",
      shape = 16
    ) +
    stat_summary(
      fun      = mean, geom = "bar",
      position = position_dodge(width = dodge_width),
      width    = 0.6, colour = "black", linewidth = 0.3
    ) +
    stat_summary(
      fun.data = mean_se, geom = "errorbar",
      position = position_dodge(width = dodge_width),
      width = 0.2, colour = "black"
    ) +
    labs(x = "Content", y = y_label, fill = "Frame") +
    scale_y_continuous(breaks = pretty(y_range, n = 7)) +
    scale_fill_manual(values = pal) +
    theme_classic(base_size = 12) +
    theme(legend.position = "top")
  
  # ---- Significance brackets ------------------------------------------
  # geom_signif places its label at (xmin + xmax)/2, which equals
  # (1 + n_content)/2 + offsets[lvl] — exactly the dodged lane centre.
  add_sig <- function(p, brackets) {
    for (b in brackets) {
      p <- p + geom_signif(
        xmin        = b$xmin,
        xmax        = b$xmax,
        y_position  = b$y,
        annotations = b$label,
        tip_length  = 0.02,
        vjust       = 0.5
      )
    }
    p
  }
  
  # ---- Auto-position brackets above tallest bar -----------------------
  all_sig <- c(sig_within, sig_between)
  
  if (length(all_sig) > 0) {
    bar_top <- df |>
      dplyr::group_by(frame, content) |>
      dplyr::summarise(
        bar_tip = mean(!!y_sym, na.rm = TRUE) +
          sd(!!y_sym,  na.rm = TRUE) / sqrt(dplyr::n()),
        .groups = "drop"
      ) |>
      dplyr::pull(bar_tip) |>
      max()
    
    step   <- diff(y_range) * 0.10
    margin <- diff(y_range) * 0.05
    
    orig_y_vals <- sort(unique(sapply(all_sig, `[[`, "y")))
    
    reposition <- function(brackets) {
      lapply(brackets, function(b) {
        tier <- match(b$y, orig_y_vals)
        b$y  <- bar_top + margin + (tier - 1) * step
        b
      })
    }
    
    sig_within  <- reposition(sig_within)
    sig_between <- reposition(sig_between)
    
    p <- add_sig(p, sig_within)
    p <- add_sig(p, sig_between)
    
    all_ys  <- sapply(c(sig_within, sig_between), `[[`, "y")
    y_upper <- max(all_ys) + step * 0.5
  } else {
    y_upper <- y_range[2]
  }
  
  p <- p + coord_cartesian(ylim = c(y_range[1], y_upper))
  
  # ---- Return ---------------------------------------------------------
  list(
    plot              = p,
    model_lmer        = model_lmer,
    model_lmer_simple = model_lmer_simple,
    model_lm          = model_lm,
    interaction_sig   = interaction_sig,
    p_interaction     = p_interaction
  )
}