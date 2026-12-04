# paths: analysis/paths.env (run from the repository root, or set CDH_ROOT)
source(file.path(Sys.getenv("CDH_ROOT", "."), "analysis", "cdh_config.R"))
source(file.path(cdh$code_dir, "cdh_functions.R"))   # shared helper functions
library(ncdf4)
library(data.table)
library(dplyr)
library(ggplot2)
library(ggridges)
library(scico)
library(cowplot)

source(file.path(cdh$code_dir, "5_grouped_analyses/shared/grouping_schemes.R"))
source(file.path(cdh$code_dir, "5_grouped_analyses/shared/dry_event_stats.R"))


# =============================================================================
# ridgeline_diff_vars_core.R -- per-group ridgeline charts for any grouping
# scheme, parameterized by a group provider (grouping_schemes.R) and a
# `decades` mode flag.
#
# Per-group ridgeline (joyplot) charts of week-to-week CHANGE (diff() at
# hot-week onset or persistence) in net radiation, evaporative fraction, and
# sensible heat. By default ONE STANDALONE PNG per (variable, week_type) --
# 6 files, with identical vertical rhythm across all 6; combine_variables =
# TRUE (by-decade mode only) instead writes one PNG per week_type with the 3
# variables side by side (see build_and_save_combined_row()).
#
# MODE (from `length(decades)`):
#   decades = one code (e.g. c("10"))   -> VALUE-GRADIENT mode: one ridge per
#     group, continuous fill = the diff value itself (scico "bam").
#   decades = multiple codes            -> BY-DECADE mode: one UNFILLED
#     outline curve per decade per group (fixed devon-palette decade colors).
# Everything else (unit conversion, area-weighted density, H-peak-based row
# ordering, an isolated group pinned to its own height scale/bottom row,
# bold/faded custom row labels, dashed outline for the isolated group, wide
# row spacing) is IDENTICAL between the two modes.
#
# ISOLATED GROUP (`isolate_levels`, from the provider by default, drivers
# can override it): current design supports AT MOST ONE isolated group;
# empty `isolate_levels` (the dryness and PFT providers' default) skips that
# entire code path -- every group shares one height scale, no dashed
# outline, no "own scale below" label text.
#
# GRID ALIGNMENT NOTE: the grid template (cdh$grid_file) is read via ncdf4
# (lon/lat vectors, cell weights built lon fastest) rather than terra. For
# this grid (lat running north to south) that ordering is IDENTICAL to
# terra's `values()` row-major convention, the one grouping_schemes.R's
# providers use.
# =============================================================================

DEFAULT_DIFF_FILES <- list(
  snr = list(onset = file.path(cdh$plot_dir, "diff_snr_onset.nc"),
             persistence = file.path(cdh$plot_dir, "diff_snr_persistence.nc")),
  H   = list(onset = file.path(cdh$plot_dir, "diff_H_onset.nc"),
             persistence = file.path(cdh$plot_dir, "diff_H_persistence.nc")),
  EF  = list(onset = file.path(cdh$plot_dir, "diff_EF_onset.nc"),
             persistence = file.path(cdh$plot_dir, "diff_EF_persistence.nc"))
)
SEC_PER_DAY <- 24 * 3600  # 86400; each "weekly_ts" ssr layer is a daily accumulation, J m^-2 -> W m^-2
DECADE_LABELS <- c("80" = "1980s", "90" = "1990s", "00" = "2000s", "10" = "2010s")

# Weighted quantile(s) at arbitrary probabilities.
weighted_quantile <- function(x, w, probs) {
  if (length(x) == 0) return(rep(NA_real_, length(probs)))
  if (length(x) == 1) return(rep(x[1], length(probs)))
  ord <- order(x)
  xs <- x[ord]; ws <- w[ord]
  cw <- (cumsum(ws) - 0.5 * ws) / sum(ws)
  approx(cw, xs, xout = probs, rule = 2)$y
}

read_diff <- function(path, decade_code) {
  nc <- nc_open(path)
  on.exit(nc_close(nc))
  varname <- grep(paste0("_", decade_code, "$"), names(nc$var), value = TRUE)
  if (length(varname) != 1) stop("Expected exactly one '_", decade_code, "' variable in ", path,
                                  ", found: ", paste(names(nc$var), collapse = ", "))
  as.vector(ncvar_get(nc, varname))
}

compute_weighted_density_df <- function(dt_var, n = 512) {
  groups <- split(dt_var, dt_var$group_label, drop = FALSE)
  bind_rows(lapply(names(groups), function(g) {
    d <- groups[[g]]
    d <- d[is.finite(d$value) & is.finite(d$weight) & d$weight > 0, ]
    if (nrow(d) < 2) return(NULL)
    w <- d$weight / sum(d$weight)
    dd <- stats::density(d$value, weights = w, n = n)
    data.frame(group_label = g, x = dd$x, density = dd$y)
  }))
}

run_ridgeline_diff_vars <- function(
    provider,
    decades          = c("10"),               # length 1 -> value-gradient mode; length > 1 -> by-decade outline mode
    var_order        = c("snr", "EF", "H"),
    var_titles       = c(snr = "Net radiation Δ (W m⁻²)", EF = "Evaporative fraction Δ (dimensionless)",
                          H = "Sensible heat (H) Δ (W m⁻²)"),
    diff_files       = DEFAULT_DIFF_FILES,
    isolate_levels   = provider$isolate_levels,  # at most 1 supported -- see header
    order_by_var     = "H",
    group_order      = NULL,       # character vector of provider codes, in TOP-to-bottom display order -- e.g. dryness: provider$levels (ordinal, driest last). Safe to pass the full level set verbatim: any code also in `isolate_levels` is dropped automatically (see section 5b), the rest keep group_order's relative order. NULL -> existing H-peak-location ordering (default, unchanged for every already-verified driver)
    group_axis_label = "group",
    grid_ref_file    = cdh$grid_file,
    peaks_path       = file.path(cdh$rdata_dir, "dry_peaks_80_90_00_10.RData"),
    out_dir          = cdh$fig_dir,
    out_filename_fn  = NULL,
    combine_variables   = FALSE,   # TRUE: one PNG per week_type with all 3 variables as side-by-side
                                    # columns (var_order order) instead of 6 standalone PNGs. By-decade
                                    # mode only -- see section 6's header comment for why this is
                                    # feasible here but was abandoned for the 2010s value-gradient mode.
    combined_rel_widths = c(1.7, 1, 1),  # cowplot rel_widths for the 3-column row; leftmost wider for row labels
    combined_fig_width  = 26,            # inches; total width of the combined 3-column figure
    label_margin_left   = 730,           # pt; left plot.margin on any panel that draws row labels
    show_title          = TRUE,          # FALSE omits the per-panel variable title (multi_decade mode only)
    text_scale          = 1,             # multiplies every text element's size (row labels, axis, legend, title)
    detail_alpha        = 1,             # alpha for the detail (n / %-dry-area) row-label text, < 1 to fade it
    detail_color        = "gray45",      # color for the detail row-label text
    axis_text_size      = 15,            # base x-axis tick label size (before text_scale)
    detail_text_size    = 5.3,           # base detail row-label text size (before text_scale)
    legend_text_size    = 15,            # base legend title + key-label size (before text_scale)
    legend_text_margin_r = 0             # pt; extra right-margin on each legend label, to space out legend keys
                                          # (right-only, on purpose -- grows the gap to the NEXT key without
                                          # touching the gap between a key's own swatch and its own label)
) {
  stopifnot(length(isolate_levels) <= 1, order_by_var %in% var_order)
  multi_decade <- length(decades) > 1
  if (combine_variables && !multi_decade) {
    stop("combine_variables=TRUE is only supported in by-decade mode (length(decades) > 1)")
  }
  decade_labels_used <- DECADE_LABELS[decades]

  out_filename_fn <- out_filename_fn %||% function(variable_key, week_type) {
    mode_tag <- if (multi_decade) "decades" else "2010s"
    sprintf("%s_ridgeline_%s_%s_%s.png", provider$scheme, mode_tag, variable_key, week_type)
  }

  # -----------------------------------------------------------------------
  # 1. Grid geometry (any file on the standard 1440x720 grid works) +
  #    this provider's group membership + row-label detail text.
  # -----------------------------------------------------------------------
  cat("Reading grid geometry...\n")
  nc_grid <- nc_open(grid_ref_file)
  lon <- ncvar_get(nc_grid, "lon"); lat <- ncvar_get(nc_grid, "lat")
  nc_close(nc_grid)
  n_lon <- length(lon); n_lat <- length(lat)
  lat_weight <- cos(lat * pi / 180)
  cell_weight <- rep(lat_weight, each = n_lon)

  group_vec <- provider$cell_group
  stopifnot(length(cell_weight) == length(group_vec))

  group_label_lookup <- provider$labels   # code -> display label

  if (!multi_decade) {
    dry_stats <- compute_dry_event_stats(provider, decades[1], peaks_path = peaks_path)
    group_detail_lookup <- setNames(vapply(provider$levels, function(g) {
      row <- dry_stats[dry_stats$group == g, ]
      format_dry_event_label(row$pct_dry_area, row$n_cells_dry)
    }, character(1)), provider$levels)
  } else {
    # Cells with >=1 dry event in EVERY decade being pooled -- pct_dry_area is
    # decade-relative by dry_event_stats.R's own definition, so pooling it
    # across decades has no clean meaning; a fixed intersection set instead
    # gives one stable, well-defined figure. Computed locally (not via the
    # shared helper, which only supports per-decade stats).
    e <- new.env()
    load(peaks_path, envir = e)
    cell_ids_by_decade <- lapply(decades, function(dc) {
      evlist <- get(paste0("dry_events_", dc), envir = e)
      has_ev <- vapply(evlist, function(x) is.data.frame(x$result) && nrow(x$result) > 0, logical(1))
      vapply(evlist[has_ev], function(x) x$cell_id, numeric(1))
    })
    intersect_cell_ids <- Reduce(intersect, cell_ids_by_decade)
    cat("Cells with >=1 dry event in ALL", length(decades), "decades used:", length(intersect_cell_ids), "\n")

    cell_area_vec <- cell_area_km2()
    intersect_dt <- data.table(cell_id = intersect_cell_ids,
                                group = group_vec[intersect_cell_ids],
                                area  = cell_area_vec[intersect_cell_ids])
    intersect_dt <- intersect_dt[!is.na(group)]
    total_dry_area <- sum(intersect_dt$area)
    by_group <- intersect_dt[, .(n_cells_dry = .N, dry_area_km2 = sum(area)), by = group]
    by_group[, pct_dry_area := if (total_dry_area > 0) 100 * dry_area_km2 / total_dry_area else 0]
    by_group <- merge(data.table(group = provider$levels), by_group, by = "group", all.x = TRUE)
    by_group[is.na(n_cells_dry), `:=`(n_cells_dry = 0L, dry_area_km2 = 0, pct_dry_area = 0)]

    group_detail_lookup <- setNames(vapply(provider$levels, function(g) {
      row <- by_group[group == g]
      paste0(format_dry_event_label(row$pct_dry_area, row$n_cells_dry),
             "\n(cells with a dry event in every decade)")
    }, character(1)), provider$levels)
  }
  cat(sprintf("Showing all %d %s groups (no exclusion filter).\n", length(provider$levels), provider$scheme))

  isolated_code  <- if (length(isolate_levels) == 1) isolate_levels else NULL
  isolated_label <- if (!is.null(isolated_code)) group_label_lookup[[isolated_code]] else NULL
  if (!is.null(isolated_code)) {
    group_detail_lookup[isolated_code] <- paste0(group_detail_lookup[isolated_code], "\n(own scale below)")
  }
  main_codes <- setdiff(provider$levels, isolate_levels)
  provisional_levels <- group_label_lookup[c(isolate_levels, main_codes)]  # provisional; final order in section 5b

  # -----------------------------------------------------------------------
  # 2/3. Read all needed (variable x week_type x decade) grids up front, so
  #    the shared color/axis limits can pool across the full scope in use.
  # -----------------------------------------------------------------------
  cat("Reading diff_*.nc layers for decade(s):", paste(decades, collapse = ", "), "...\n")
  long_tables <- list()
  for (wt in c("onset", "persistence")) {
    rows <- list()
    for (dc in decades) {
      snr_wm2 <- read_diff(diff_files$snr[[wt]], dc) / SEC_PER_DAY
      H_raw   <- read_diff(diff_files$H[[wt]],   dc)
      EF_raw  <- read_diff(diff_files$EF[[wt]],  dc)
      # EF change is bounded at +/-1 by construction (difference of two [0,1]
      # evaporative-fraction values) -- values outside that are a data
      # artifact (near-zero-denominator EF blowup, concentrated in arid/
      # desert cells), not a real signal. Same fix as in
      # violin_split_diff_vars_core.R (2026-09-18).
      EF_raw[EF_raw > 1 | EF_raw < -1] <- NA
      rows[[dc]] <- bind_rows(
        data.frame(group = group_vec, weight = cell_weight, variable = "snr", decade = dc, value = snr_wm2),
        data.frame(group = group_vec, weight = cell_weight, variable = "EF",  decade = dc, value = EF_raw),
        data.frame(group = group_vec, weight = cell_weight, variable = "H",   decade = dc, value = H_raw)
      )
    }
    dt <- bind_rows(rows) %>%
      filter(!is.na(value) & !is.na(group)) %>%
      mutate(
        variable    = factor(variable, levels = var_order),
        decade      = factor(decade_labels_used[decade], levels = decade_labels_used),
        group_label = factor(group_label_lookup[as.character(group)], levels = provisional_levels)
      )
    cat(" ", wt, "- rows:", nrow(dt), "\n")
    long_tables[[wt]] <- dt
  }

  # -----------------------------------------------------------------------
  # 4. Axis window (+ color limits in value-gradient mode) -- pooled across
  #    week-types and every decade in `decades`.
  # -----------------------------------------------------------------------
  pooled <- bind_rows(long_tables)
  robust_abs_bound <- function(value, weight) max(abs(weighted_quantile(value, weight, c(0.01, 0.99))))
  axis_limits <- setNames(sapply(var_order, function(v) {
    vv <- pooled %>% filter(variable == v)
    robust_abs_bound(vv$value, vv$weight)
  }), var_order)
  cat("Per-variable axis limits (+/-):", paste(sprintf("%s=%.3g", names(axis_limits), axis_limits), collapse = ", "), "\n")

  if (!multi_decade) {
    hsnr_vals  <- pooled %>% filter(variable %in% c("snr", "H"))
    ef_vals    <- pooled %>% filter(variable == "EF")
    hsnr_limit <- robust_abs_bound(hsnr_vals$value, hsnr_vals$weight)
    ef_limit   <- robust_abs_bound(ef_vals$value,   ef_vals$weight)
    hsnr_limits <- c(-hsnr_limit, hsnr_limit)
    ef_limits   <- c(-ef_limit, ef_limit)
    cat(sprintf("Shared COLOR limits -- snr & H: +/-%.3g W/m^2 | EF: +/-%.3g\n", hsnr_limit, ef_limit))
  } else {
    decade_colors <- setNames(scico(length(decades), palette = "devon", direction = -1, begin = 0.15, end = 0.85),
                               decade_labels_used)
  }

  # -----------------------------------------------------------------------
  # 5. Weighted density curves, per (variable, week_type[, decade], group).
  # -----------------------------------------------------------------------
  cat("\nComputing weighted density curves", if (multi_decade) "(by-decade mode -- more data, takes longer)...\n" else "...\n")
  dens_tables <- list()
  for (wt in c("onset", "persistence")) {
    dens_tables[[wt]] <- list()
    for (v in var_order) {
      if (!multi_decade) {
        dv <- long_tables[[wt]] %>% filter(variable == v)
        df <- compute_weighted_density_df(dv)
        df$group_label <- factor(df$group_label, levels = levels(dv$group_label))
        dens_tables[[wt]][[v]] <- df
      } else {
        dens_tables[[wt]][[v]] <- list()
        for (dl in decade_labels_used) {
          dv <- long_tables[[wt]] %>% filter(variable == v, decade == dl)
          df <- compute_weighted_density_df(dv)
          df$group_label <- factor(df$group_label, levels = levels(dv$group_label))
          dens_tables[[wt]][[v]][[dl]] <- df
        }
      }
    }
  }

  # -----------------------------------------------------------------------
  # 5b. Final group row order. Two modes:
  #   - `group_order` supplied (driver-specified, e.g. dryness's ordinal
  #     provider$levels): used as-is, top-to-bottom.
  #   - `group_order` NULL (default): main groups sorted by where their
  #     `order_by_var` distribution peaks (pooled across week-types AND
  #     every decade in `decades`, as ONE combined density curve per group
  #     over pooled raw values -- NOT the tallest point across several
  #     separately-computed sub-curves, which lets one noisy sub-curve
  #     decide a whole group's rank).
  # Isolated group (if any) pinned to the bottom regardless of which mode
  # produced `main_group_order` -- a data-driven necessity (its own scale),
  # not a "natural" ordering choice.
  # -----------------------------------------------------------------------
  if (!is.null(group_order)) {
    # intersect() preserves group_order's own sequence and drops isolate_levels
    # automatically if present -- a driver can pass provider$levels verbatim
    # without hand-stripping whichever code (if any) is isolated.
    resolved_order <- intersect(group_order, main_codes)
    stopifnot(setequal(resolved_order, main_codes))
    main_group_order <- unname(group_label_lookup[resolved_order])
    cat("\nGroup order: driver-specified (group_order), top-to-bottom:\n")
    print(main_group_order)
  } else {
    h_pooled_raw <- bind_rows(long_tables[["onset"]], long_tables[["persistence"]]) %>%
      filter(variable == order_by_var, !(group %in% isolate_levels))
    h_dens_for_order <- compute_weighted_density_df(h_pooled_raw)
    peak_x_by_group <- h_dens_for_order %>% group_by(group_label) %>%
      slice_max(density, n = 1, with_ties = FALSE) %>% ungroup()
    main_group_order <- peak_x_by_group %>% arrange(desc(x)) %>% pull(group_label) %>% as.character()
    cat(sprintf("\nGroup order by %s peak location (most positive first):\n", order_by_var))
    print(peak_x_by_group %>% arrange(desc(x)) %>% select(group_label, peak = x))
  }

  group_levels <- if (!is.null(isolated_label)) c(isolated_label, rev(main_group_order)) else rev(main_group_order)
  for (wt in c("onset", "persistence")) for (v in var_order) {
    if (!multi_decade) {
      dens_tables[[wt]][[v]]$group_label <- factor(as.character(dens_tables[[wt]][[v]]$group_label), levels = group_levels)
    } else {
      for (dl in decade_labels_used) {
        dens_tables[[wt]][[v]][[dl]]$group_label <- factor(as.character(dens_tables[[wt]][[v]][[dl]]$group_label),
                                                             levels = group_levels)
      }
    }
  }

  row_label_df <- data.frame(
    group_label = factor(group_levels, levels = group_levels),
    name_text   = group_levels,
    detail_text = group_detail_lookup[vapply(group_levels, function(nm)
      names(group_label_lookup)[group_label_lookup == nm], character(1))]
  )

  # -----------------------------------------------------------------------
  # 5c. Height reference(s): the isolated group (if any) gets its OWN
  #     reference (max of its own curves only); every other group shares a
  #     second, common reference (99th pct of the pooled other groups'
  #     density) -- both pooled across week-types and every decade in use,
  #     so a group/decade's ridge height is comparable to every other
  #     decade's for that same group/variable.
  # -----------------------------------------------------------------------
  all_dens_by_var <- function(v) {
    if (!multi_decade) bind_rows(lapply(c("onset", "persistence"), function(wt) dens_tables[[wt]][[v]]))
    else bind_rows(lapply(c("onset", "persistence"), function(wt) bind_rows(dens_tables[[wt]][[v]])))
  }
  height_ref_main_by_var <- setNames(sapply(var_order, function(v) {
    d <- all_dens_by_var(v)
    if (!is.null(isolated_label)) d <- d %>% filter(group_label != isolated_label)
    unname(quantile(d$density, 0.99, na.rm = TRUE))
  }), var_order)
  if (!is.null(isolated_label)) {
    height_ref_isolated_by_var <- setNames(sapply(var_order, function(v) {
      d <- all_dens_by_var(v) %>% filter(group_label == isolated_label)
      max(d$density, na.rm = TRUE)
    }), var_order)
    cat("Isolated group's own height-reference (max, its own curves) per variable:",
        paste(sprintf("%s=%.4g", names(height_ref_isolated_by_var), height_ref_isolated_by_var), collapse = ", "), "\n")
  }
  cat("Shared height-reference (99th pct, excl. isolated) per variable:",
      paste(sprintf("%s=%.4g", names(height_ref_main_by_var), height_ref_main_by_var), collapse = ", "), "\n")

  # -----------------------------------------------------------------------
  # 6. One standalone PNG per (variable, week_type).
  # -----------------------------------------------------------------------
  make_ridge_plot <- function(dens_df_var, variable_key, show_row_labels = TRUE, show_legend = TRUE) {
    is_ef <- variable_key == "EF"
    xlim  <- if (is_ef) c(-0.1, 0.1) else c(-1, 1) * axis_limits[variable_key] * 1.15
    label_x <- xlim[1] - 0.03 * diff(xlim)
    pad <- 0.01 * diff(xlim)
    dens_df_var <- dens_df_var[dens_df_var$x >= xlim[1] - pad & dens_df_var$x <= xlim[2] + pad, ]

    base_aes <- if (!multi_decade) aes(x = x, y = group_label, height = height, fill = x)
                else aes(x = x, y = group_label, height = height, color = decade,
                         group = interaction(group_label, decade))
    p <- ggplot(dens_df_var, base_aes) +
      geom_vline(xintercept = 0, color = "gray40", linewidth = 0.4)

    if (!multi_decade) {
      legend_title <- if (is_ef) expression(Delta * "EF") else bquote(Delta * .(variable_key) ~ "[W/m"^2 * "]")
      p <- p +
        geom_ridgeline_gradient(aes(linetype = is_isolated), color = "black", linewidth = 0.3,
                                 scale = 1.8, min_height = 0.003) +
        scale_linetype_manual(values = c("FALSE" = "solid", "TRUE" = "dashed"), guide = "none") +
        scale_fill_scico(palette = "bam", direction = if (is_ef) 1 else -1, midpoint = 0,
                          limits = if (is_ef) ef_limits else hsnr_limits, oob = scales::squish, name = legend_title,
                          guide = guide_colorbar(barwidth = unit(10, "cm"), barheight = unit(0.45, "cm"),
                                                 title.position = "top", title.hjust = 0.5))
    } else {
      p <- p +
        geom_ridgeline(aes(linetype = is_isolated), fill = NA, linewidth = 0.7, scale = 1.8, min_height = 0.003) +
        scale_linetype_manual(values = c("FALSE" = "solid", "TRUE" = "dashed"), guide = "none") +
        scale_color_manual(values = decade_colors, name = "Decade")
    }

    if (show_row_labels) {
      # Nudges must keep (name_nudge + detail_nudge) < 0.5 -- rows are 1 unit
      # apart, so anything >= 0.5 makes a row's own detail text sit closer to
      # the row BELOW's name than to its own name above it (hit this exact
      # bug at 0.28/0.34 = 0.62 total). 0.26/0.16 = 0.42 keeps the own-pair
      # gap clearly smaller than the to-neighbor gap (0.58).
      p <- p +
        geom_text(data = row_label_df, aes(y = group_label, label = name_text), x = label_x,
                  hjust = 1, fontface = "bold", color = "black", size = 7.6 * text_scale, lineheight = 0.9,
                  position = position_nudge(y = 0.26), inherit.aes = FALSE) +
        geom_text(data = row_label_df, aes(y = group_label, label = detail_text), x = label_x,
                  hjust = 1, color = detail_color, alpha = detail_alpha, size = detail_text_size * text_scale, lineheight = 0.9,
                  position = position_nudge(y = -0.16), inherit.aes = FALSE)
    }

    show_title_this <- multi_decade && show_title
    p +
      coord_cartesian(xlim = xlim, ylim = c(0.3, length(group_levels) + 2.5), clip = "off") +
      scale_x_continuous(n.breaks = 6) +
      labs(x = NULL, y = NULL, title = if (show_title_this) var_titles[[variable_key]] else NULL) +
      theme_minimal(base_size = 18 * text_scale) +
      theme(
        plot.title = if (show_title_this) element_text(size = 17 * text_scale, face = "bold", hjust = 0.5, margin = margin(b = 8)) else element_blank(),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.text.x = element_text(size = axis_text_size * text_scale),
        panel.grid.major.y = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = if (show_legend) "bottom" else "none",
        legend.title = element_text(size = legend_text_size * text_scale),
        legend.text = if (legend_text_margin_r > 0)
          element_text(size = legend_text_size * text_scale, margin = margin(r = legend_text_margin_r))
          else element_text(size = legend_text_size * text_scale),
        legend.key.width = if (multi_decade) unit(1.2, "cm") else NULL,
        plot.margin = if (show_row_labels) margin(10, 14, 8, label_margin_left) else margin(10, 14, 8, 20)
      )
  }

  build_dens_for_variable <- function(week_type, variable_key) {
    if (!multi_decade) {
      dens_df_var <- dens_tables[[week_type]][[variable_key]]
    } else {
      dens_df_var <- bind_rows(lapply(decade_labels_used, function(dl) {
        d <- dens_tables[[week_type]][[variable_key]][[dl]]
        d$decade <- factor(dl, levels = decade_labels_used)
        d
      }))
    }
    is_isolated <- if (!is.null(isolated_label)) dens_df_var$group_label == isolated_label else rep(FALSE, nrow(dens_df_var))
    dens_df_var$is_isolated <- as.character(is_isolated)
    dens_df_var$height <- if (!is.null(isolated_label)) {
      ifelse(is_isolated,
             dens_df_var$density / height_ref_isolated_by_var[[variable_key]],
             dens_df_var$density / height_ref_main_by_var[[variable_key]])
    } else {
      dens_df_var$density / height_ref_main_by_var[[variable_key]]
    }
    dens_df_var
  }

  build_and_save_single <- function(week_type, variable_key) {
    cat(sprintf("\n=== %s / %s ===\n", variable_key, week_type))
    dens_df_var <- build_dens_for_variable(week_type, variable_key)
    p <- make_ridge_plot(dens_df_var, variable_key)
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    out_file <- file.path(out_dir, out_filename_fn(variable_key, week_type))
    cat("Saving plot to:", out_file, "\n")
    ggsave(out_file, p, width = 21, height = 13, dpi = 300, bg = "white")
    out_file
  }

  # combine_variables=TRUE: all 3 variables as side-by-side columns, one PNG
  # per week_type. Every panel gets legend.position="none" unconditionally
  # (not "the same legend on every panel", which still lets the panels
  # drift out of alignment) -- the ONE
  # real shared legend is extracted from the leftmost panel via
  # cowplot::get_legend() and placed once, below the row, so all 3 panels
  # are identical in shape by construction. Row labels likewise only on the
  # leftmost (first var_order) panel.
  build_and_save_combined_row <- function(week_type) {
    cat(sprintf("\n=== combined row (%s) / %s ===\n", paste(var_order, collapse = ", "), week_type))
    panel_plots <- list()
    shared_legend <- NULL
    for (i in seq_along(var_order)) {
      v <- var_order[i]
      dens_df_var <- build_dens_for_variable(week_type, v)
      is_first <- i == 1
      p <- make_ridge_plot(dens_df_var, v, show_row_labels = is_first, show_legend = is_first)
      if (is_first) {
        shared_legend <- cowplot::get_legend(p)
        p <- p + theme(legend.position = "none")
      }
      panel_plots[[v]] <- p
    }
    combined_row <- plot_grid(plotlist = panel_plots[var_order], ncol = length(var_order),
                               align = "h", axis = "tb", rel_widths = combined_rel_widths)
    final <- plot_grid(combined_row, shared_legend, ncol = 1, rel_heights = c(1, 0.07))
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    out_file <- file.path(out_dir, sprintf("%s_ridgeline_decades_combined_%s.png", provider$scheme, week_type))
    cat("Saving plot to:", out_file, "\n")
    ggsave(out_file, final, width = combined_fig_width, height = 13, dpi = 300, bg = "white")
    out_file
  }

  out_paths <- character(0)
  if (combine_variables) {
    for (wt in c("onset", "persistence")) out_paths <- c(out_paths, build_and_save_combined_row(wt))
  } else {
    for (wt in c("onset", "persistence")) for (v in var_order) out_paths <- c(out_paths, build_and_save_single(wt, v))
  }

  cat("\n=== Script completed successfully ===\n")
  invisible(list(group_levels = group_levels, main_group_order = main_group_order,
                 axis_limits = axis_limits, out_paths = out_paths,
                 height_ref_main_by_var = height_ref_main_by_var,
                 height_ref_isolated_by_var = if (!is.null(isolated_label)) height_ref_isolated_by_var else NULL,
                 dens_tables = dens_tables))  # returned mainly to support regression testing
}
