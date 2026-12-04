# paths: analysis/paths.env (run from the repository root, or set CDH_ROOT)
source(file.path(Sys.getenv("CDH_ROOT", "."), "analysis", "cdh_config.R"))
source(file.path(cdh$code_dir, "cdh_functions.R"))   # shared helper functions
library(ncdf4)
library(dplyr)
library(tidyr)
library(ggplot2)
library(cowplot)
library(data.table)

source(file.path(cdh$code_dir, "5_grouped_analyses/shared/grouping_schemes.R"))
source(file.path(cdh$code_dir, "5_grouped_analyses/shared/dry_event_stats.R"))


# =============================================================================
# boxplot_hot_week_frac_core.R -- hot-week-fraction boxplots for any grouping
# scheme, parameterized by a group provider (grouping_schemes.R).
#
# One combined multi-panel figure: hot_week_frac (%) boxplots by decade
# (1980s-2010s), one panel per group, arranged in a fixed-width grid. Compact
# letter display (BH-adjusted pairwise Wilcoxon, alpha=0.05) marks which
# decades differ significantly WITHIN each group's panel. Every group in
# provider$levels always gets a panel (blank "no data" placeholder if a
# group has zero valid cells), matching this project's no-exclusion-filter
# convention throughout.
# =============================================================================

# Compact letter display (CLD): decades sharing a letter are NOT
# significantly different (BH-adjusted pairwise Wilcoxon rank-sum test,
# alpha = 0.05). Implemented with base R only (stats::pairwise.wilcox.test,
# stats::p.adjust) plus a brute-force maximal-clique search (fine for the 4
# decade groups here). Group-scheme-agnostic.
compact_letters <- function(values_list, alpha = 0.05) {
  group_names <- names(values_list)
  n <- length(group_names)

  pw <- suppressWarnings(
    pairwise.wilcox.test(
      x = unlist(values_list, use.names = FALSE),
      g = rep(group_names, times = sapply(values_list, length)),
      p.adjust.method = "BH"
    )
  )
  pmat <- pw$p.value

  get_p <- function(gi, gj) {
    if (gi %in% rownames(pmat) && gj %in% colnames(pmat) && !is.na(pmat[gi, gj])) return(pmat[gi, gj])
    if (gj %in% rownames(pmat) && gi %in% colnames(pmat) && !is.na(pmat[gj, gi])) return(pmat[gj, gi])
    NA_real_
  }

  not_sig <- matrix(TRUE, n, n, dimnames = list(group_names, group_names))
  for (i in 1:n) for (j in 1:n) if (i != j) {
    p_ij <- get_p(group_names[i], group_names[j])
    not_sig[i, j] <- is.na(p_ij) || p_ij > alpha
  }

  idx <- seq_len(n)
  all_combos <- unlist(lapply(n:1, function(k) combn(idx, k, simplify = FALSE)), recursive = FALSE)
  is_clique <- function(combo) {
    if (length(combo) == 1) return(TRUE)
    pairs <- combn(combo, 2, simplify = FALSE)
    all(vapply(pairs, function(p) not_sig[p[1], p[2]], logical(1)))
  }
  cliques <- Filter(is_clique, all_combos)
  maximal <- Filter(function(c1) {
    !any(vapply(cliques, function(c2) length(c2) > length(c1) && all(c1 %in% c2), logical(1)))
  }, cliques)
  maximal <- unique(maximal)

  assigned <- setNames(vector("list", n), group_names)
  for (i in 1:n) assigned[[i]] <- character(0)
  for (k in seq_along(maximal)) {
    for (g in maximal[[k]]) assigned[[g]] <- c(assigned[[g]], letters[k])
  }

  data.frame(
    decade = group_names,
    cld = vapply(assigned, function(x) paste(sort(unique(x)), collapse = ""), character(1)),
    row.names = NULL
  )
}

run_boxplot_hot_week_frac <- function(
    provider,
    hot_week_file    = file.path(cdh$plot_dir, "hot_week_frac.nc"),
    n_cols           = 3,
    group_axis_label = "group",
    panel_title_fn   = NULL,   # function(code) -> panel title string. NULL -> wrapped provider$labels
    peaks_path       = file.path(cdh$rdata_dir, "dry_peaks_80_90_00_10.RData"),
    out_dir          = cdh$fig_dir,
    out_filename_fig = NULL,   # NULL -> sprintf("%s_boxplots.png", provider$scheme)
    out_filename_csv = NULL,   # NULL -> sprintf("%s_summary_stats.csv", provider$scheme)
    show_title       = TRUE,   # FALSE omits the "Hot Week Fraction by ..." title row entirely
    show_caption     = TRUE,   # FALSE omits the italic footnote row entirely
    text_scale       = 1,      # multiplies every text element's size (panel title, axis, CLD letters, n-labels)
    box_width        = 0.75,   # geom_boxplot width -- ggplot's own default is 0.75
    fig_width        = NULL,   # NULL -> 15 (unchanged default)
    fig_height       = NULL    # NULL -> 2.6*n_rows + 1.2 (unchanged default)
) {
  panel_title_fn <- panel_title_fn %||% function(code) paste(strwrap(provider$labels[[code]], width = 38), collapse = "\n")

  # Headroom above the 0-100% data range for the CLD-letter + n-label stack,
  # scaled with text_scale so bigger text gets proportionally more room --
  # fixed offsets tuned at text_scale=1 (letter +22, n-label +8, top +38
  # above the 100% axis max). Headroom that does not scale with font size
  # lets the letters overlap the whiskers.
  letter_y <- 100 + 22 * text_scale
  n_y      <- 100 + 8  * text_scale
  ylim_top <- 100 + 38 * text_scale

  # -----------------------------------------------------------------------
  # 1. Read NetCDF
  # -----------------------------------------------------------------------
  cat("Reading NetCDF files...\n")
  nc_hot <- nc_open(hot_week_file)
  hot_week_1980s <- ncvar_get(nc_hot, "hot_week_frac_1980s")
  hot_week_1990s <- ncvar_get(nc_hot, "hot_week_frac_1990s")
  hot_week_2000s <- ncvar_get(nc_hot, "hot_week_frac_2000s")
  hot_week_2010s <- ncvar_get(nc_hot, "hot_week_frac_2010s")
  nc_close(nc_hot)
  cat("Hot week data loaded: dimensions", dim(hot_week_1980s), "\n")

  group_vec <- provider$cell_group

  # -----------------------------------------------------------------------
  # 2. Dry-event footprint stats (informational only) -- no group is
  #    excluded; each decade's box gets its own N + this group's % of that
  #    decade's dry-affected land.
  # -----------------------------------------------------------------------
  dry_stats <- compute_dry_event_stats(provider, c("80", "90", "00", "10"), peaks_path = peaks_path)
  setDF(dry_stats)
  dry_stats$group <- as.character(dry_stats$group)

  # -----------------------------------------------------------------------
  # 3. Prepare data (vectorized)
  # -----------------------------------------------------------------------
  cat("\nPreparing data (vectorized approach)...\n")
  hot_week_long <- data.frame(
    group      = group_vec,
    frac_1980s = as.vector(hot_week_1980s),
    frac_1990s = as.vector(hot_week_1990s),
    frac_2000s = as.vector(hot_week_2000s),
    frac_2010s = as.vector(hot_week_2010s)
  )

  cat("Pivoting to long format...\n")
  hot_week_long <- hot_week_long %>%
    pivot_longer(cols = starts_with("frac_"), names_to = "decade", names_prefix = "frac_",
                 values_to = "hot_week_frac") %>%
    mutate(decade = factor(decade, levels = c("1980s", "1990s", "2000s", "2010s")))

  cat("Filtering valid data...\n")
  hot_week_long <- hot_week_long %>%
    filter(!is.na(hot_week_frac) & !is.na(group))

  # Fixed provider$levels factor (not sort(unique(group))) so every group
  # keeps its panel even if one happens to have zero valid rows.
  hot_week_long <- hot_week_long %>%
    mutate(group_label = factor(provider$labels[group], levels = provider$labels[provider$levels]))

  cat("Data prepared. Rows:", nrow(hot_week_long), "\n")
  cat("Unique groups:", n_distinct(hot_week_long$group), "of", length(provider$levels), "\n")

  # -----------------------------------------------------------------------
  # 4/5. One boxplot panel per group
  # -----------------------------------------------------------------------
  cat("\nCreating boxplots...\n")
  pairwise_results <- list()
  plot_list <- list()

  for (g in provider$levels) {
    group_df <- hot_week_long %>% filter(group == g)
    panel_title <- panel_title_fn(g)

    if (nrow(group_df) == 0) {
      p <- ggplot() +
        annotate("text", x = 2.5, y = 50, label = "no data", size = 3.5 * text_scale, color = "gray50") +
        scale_x_discrete(limits = levels(hot_week_long$decade)) +
        labs(title = panel_title, x = "Decade", y = "Hot Week Fraction (%)") +
        theme_minimal() +
        theme(plot.title = element_text(size = 11 * text_scale, face = "bold", hjust = 0.5),
              axis.title = element_text(size = 10 * text_scale), axis.text = element_text(size = 9 * text_scale),
              panel.grid.major.y = element_line(color = "gray90"), panel.grid.minor.y = element_blank()) +
        coord_cartesian(ylim = c(0, ylim_top), clip = "off")
      plot_list[[g]] <- p
      next
    }

    values_list <- split(group_df$hot_week_frac, group_df$decade)
    values_list <- values_list[sapply(values_list, length) > 0]

    cld_df <- compact_letters(values_list)
    cld_df$y_pos <- letter_y
    cld_df$decade <- factor(cld_df$decade, levels = levels(group_df$decade))

    cld_df$n_actual <- sapply(as.character(cld_df$decade), function(d) length(values_list[[d]]))
    dry_group <- dry_stats[dry_stats$group == g, ]
    pct_by_decade <- setNames(dry_group$pct_dry_area, as.character(dry_group$decade))
    cld_df$pct_dry_area <- pct_by_decade[as.character(cld_df$decade)]
    cld_df$n_label <- sprintf("n=%s\n%.1f%%", format(cld_df$n_actual, big.mark = ","), cld_df$pct_dry_area)
    cld_df$n_y_pos <- n_y

    kw <- suppressWarnings(kruskal.test(hot_week_frac ~ decade, data = group_df))
    # PLAIN label here (not panel_title_fn(g), which may be a wrapped
    # multi-line string) -- must match hot_week_long$group_label exactly for
    # the left_join() below to succeed.
    pairwise_results[[g]] <- data.frame(
      group_label = provider$labels[[g]], decade = cld_df$decade, cld = cld_df$cld,
      n_actual = cld_df$n_actual, pct_dry_area = cld_df$pct_dry_area, kruskal_pvalue = kw$p.value
    )

    p <- ggplot(group_df, aes(x = decade, y = hot_week_frac, fill = decade)) +
      geom_boxplot(alpha = 0.7, outlier.size = 1.5, width = box_width) +
      geom_text(data = cld_df, aes(x = decade, y = y_pos, label = cld),
                inherit.aes = FALSE, fontface = "bold", size = 3.2 * text_scale) +
      geom_text(data = cld_df, aes(x = decade, y = n_y_pos, label = n_label),
                inherit.aes = FALSE, size = 2.1 * text_scale, color = "gray30", lineheight = 0.85) +
      labs(title = panel_title, x = "Decade", y = "Hot Week Fraction (%)") +
      theme_minimal() +
      theme(plot.title = element_text(size = 11 * text_scale, face = "bold", hjust = 0.5),
            axis.title = element_text(size = 10 * text_scale), axis.text = element_text(size = 9 * text_scale),
            legend.position = "none",
            panel.grid.major.y = element_line(color = "gray90"), panel.grid.minor.y = element_blank()) +
      scale_fill_brewer(palette = "Set2") +
      scale_y_continuous(breaks = seq(0, 100, 25)) +
      coord_cartesian(ylim = c(0, ylim_top), clip = "off")

    plot_list[[g]] <- p
  }

  # -----------------------------------------------------------------------
  # 6. Combine + save
  # -----------------------------------------------------------------------
  n_groups <- length(plot_list)
  n_rows <- ceiling(n_groups / n_cols)
  cat("Creating combined plot with", n_groups, "groups in grid", n_cols, "x", n_rows, "\n")

  combined_plot <- plot_grid(plotlist = plot_list[provider$levels], ncol = n_cols, align = "hv")

  blocks  <- list()
  heights <- numeric(0)

  if (show_title) {
    title_plot <- ggdraw() +
      draw_label(sprintf("Hot Week Fraction by %s and Decade", group_axis_label), size = 16 * text_scale, fontface = "bold")
    blocks  <- c(blocks, list(title_plot))
    heights <- c(heights, 0.05)
  }

  blocks  <- c(blocks, list(combined_plot))
  heights <- c(heights, 1)

  if (show_caption) {
    caption_text <- sprintf(paste0(
      "All %d %s groups are shown, no exclusion filter; a group with no valid data in a decade (or at all) is left blank. ",
      "Letters denote pairwise Wilcoxon rank-sum tests (BH-adjusted, alpha = 0.05) between decades within a group; ",
      "decades sharing a letter are not significantly different. Below each letter: n = valid (non-NA) grid cells feeding ",
      "that box, and this group's %% of that decade's total dry-affected land area (its share among all land with >=1 dry event that decade)."),
      length(provider$levels), provider$scheme)

    caption_plot <- ggdraw() +
      draw_label(paste(strwrap(caption_text, width = 160), collapse = "\n"), size = 9 * text_scale, fontface = "italic", lineheight = 1.2)
    blocks  <- c(blocks, list(caption_plot))
    heights <- c(heights, 0.06)
  }

  final_plot <- if (length(blocks) == 1) blocks[[1]] else plot_grid(plotlist = blocks, ncol = 1, rel_heights = heights)

  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  out_filename_fig <- out_filename_fig %||% sprintf("%s_boxplots.png", provider$scheme)
  output_file <- file.path(out_dir, out_filename_fig)
  cat("Saving plot to:", output_file, "\n")
  fig_height <- fig_height %||% (2.6 * n_rows + 1.2)
  fig_width  <- fig_width  %||% 15
  ggsave(output_file, final_plot, width = fig_width, height = fig_height, dpi = 300, bg = "white")
  cat("Plot saved successfully!\n")

  # -----------------------------------------------------------------------
  # 7. Summary statistics + CSV
  # -----------------------------------------------------------------------
  cat("\n=== Summary Statistics ===\n")
  sig_letters <- bind_rows(pairwise_results) %>% select(group_label, decade, cld, kruskal_pvalue)

  summary_stats <- hot_week_long %>%
    group_by(group_label, decade) %>%
    summarise(median = median(hot_week_frac, na.rm = TRUE), mean = mean(hot_week_frac, na.rm = TRUE),
              sd = sd(hot_week_frac, na.rm = TRUE), min = min(hot_week_frac, na.rm = TRUE),
              max = max(hot_week_frac, na.rm = TRUE), n = n(), .groups = "drop") %>%
    left_join(sig_letters, by = c("group_label", "decade"))

  print(summary_stats)

  out_filename_csv <- out_filename_csv %||% sprintf("%s_summary_stats.csv", provider$scheme)
  csv_file <- file.path(out_dir, out_filename_csv)
  write.csv(summary_stats, csv_file, row.names = FALSE)
  cat("\nSummary statistics saved to:", csv_file, "\n")

  cat("\n=== Script completed successfully ===\n")
  invisible(list(summary_stats = summary_stats, hot_week_long = hot_week_long,
                 out_path_fig = output_file, out_path_csv = csv_file))
}
