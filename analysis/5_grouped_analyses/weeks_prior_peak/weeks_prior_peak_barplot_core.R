# paths: analysis/paths.env (run from the repository root, or set CDH_ROOT)
source(file.path(Sys.getenv("CDH_ROOT", "."), "analysis", "cdh_config.R"))
source(file.path(cdh$code_dir, "cdh_functions.R"))   # shared helper functions
library(terra)
library(data.table)
library(ggplot2)
library(scico)
library(cowplot)

source(file.path(cdh$code_dir, "5_grouped_analyses/shared/grouping_schemes.R"))
source(file.path(cdh$code_dir, "5_grouped_analyses/shared/dry_event_stats.R"))


# =============================================================================
# weeks_prior_peak_barplot_core.R -- weeks-before-peak barplot for any
# grouping scheme, parameterized by a group provider (grouping_schemes.R).
#
# Weeks-before-peak composite: bar height = a duration-survival curve (area
# of dry events whose duration reaches at least |offset| weeks, each event's
# area counted once at event level ("area_drys"), NOT a per-week cumulative
# sum). Split into 3 stacked
# segments at each offset: dry_only (grey) / onset / persistence (coloured
# by the area-weighted median of the per-occurrence change in plot_variable).
#
# Segment colours use the per-OCCURRENCE median from offset_diffs_<var>.rds
# (one row per cell x event x heat week -- see dryness_offset_diffs.R), for
# every scheme. Unlike a per-CELL median from diff_<var>_onset/persistence.nc
# it keeps the weeks-before-peak axis, and it does not depend on the
# grouping scheme.
#
# CACHE: fully scheme- AND variable-independent. Holds only
# heat_dt (cell_id/event_idx/offset/category/area) and events_slim
# (cell_id/start/peak/area), for EVERY cell with a dry event that decade,
# with no group filtering at all -- filtering by whichever provider's
# cell_group is NA happens after loading the cache, so ONE cache serves
# dryness, PFT and any future scheme, for any plot_variable. Tagged
# with cache_version so a cache without the current tag is detected and
# rebuilt once, never silently reused.
# Long job (first run only, while the cache is built): run in tmux.
#
# cell_id is row-major (matches apply_to_raster_blocks()), so it lines up
# cell-for-cell with values() from any raster on the same 0.25 deg, 1440 x
# 720 grid without resampling.
# =============================================================================

CACHE_VERSION <- "v2_scheme_agnostic"

run_weeks_prior_peak_barplot <- function(
    provider,                      # a group provider from grouping_schemes.R
    plot_variable    = "EF",       # "EF", "H" or "snr" -- selects offset_diffs_<var>.rds
    decade           = "10",
    offset_min       = -50,
    offset_max       = 0,
    min_cells        = 50,         # reliability cutoff: colour NA'd below this many distinct contributing cells at an offset
    flip_vars        = c("EF"),    # vars where LOWER Delta = warmer -> pink at the low end of the fill scale

    # --- layout: these are the genuinely scheme-specific choices (the provider itself does
    # not own ordering/layout, drivers do) ---
    groups_per_row   = 3,
    shared_y_axis    = FALSE,      # TRUE: one y-axis + one x10^n for all panels (comparable across groups, best for few/similar-sized groups). FALSE: each row auto-scales to its own groups (best for many/wildly-different-sized groups)
    group_order      = NULL,       # character vector (provider$levels order) OR function(dur_dt) -> character vector, for data-dependent orderings (e.g. largest-affected-area-first). NULL -> provider$levels as-is
    panel_labels     = NULL,       # named character vector, code -> facet strip label. NULL -> provider$labels as-is
    class_col_name   = "group",    # name of the group column in the exported CSV (e.g. "dryness_class")
    region_label_map = NULL,       # named vector, code -> descriptive CSV "region" name. NULL -> provider$labels

    # --- text (driver-owned wording, per the plan -- core only handles the sizing/wrapping math) ---
    plot_title       = NULL,       # NULL -> a generic default
    caption_text     = NULL,       # NULL -> a generic default
    group_axis_label = "group",    # e.g. "long-term dryness class" / "PFT class" -- used in the generic title/caption/x-axis text when plot_title/caption_text are NULL

    # --- sizing (inches) ---
    fig_width        = NULL,       # NULL -> 3.5 * groups_per_row + 2
    row_height_in    = 3.4,
    title_in         = 0.5,
    legend_in        = 0.75,

    # --- I/O ---
    out_path_fig     = NULL,       # NULL -> Figures/.../weeks_prior_peak_barplot_<scheme>_<var>.png
    out_path_csv     = NULL,       # NULL -> Figures/.../weeks_prior_peak_area_pct_by_<scheme>.png -- set to NA to skip the CSV export
    raw_cache_path   = file.path(cdh$rdata_dir, "weeks_prior_peak_raw.rds"),
    use_cache        = TRUE,
    peaks_path       = file.path(cdh$rdata_dir, "dry_peaks_80_90_00_10.RData"),
    hot_weeks_path   = file.path(cdh$rdata_dir, "hot_weeks_80_90_00_10.RData"),
    offset_diffs_dir = cdh$rdata_dir,
    fig_dir          = cdh$fig_dir
) {
  dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
  scico_direction <- if (plot_variable %in% flip_vars) 1 else -1

  # -----------------------------------------------------------------------
  # 1-4. Structural per-event / per-heat-week tables, cached, scheme- and
  #      variable-independent (see header comment).
  # -----------------------------------------------------------------------
  raw_cache <- if (use_cache && file.exists(raw_cache_path)) readRDS(raw_cache_path) else NULL
  cache_ok  <- !is.null(raw_cache) && identical(raw_cache$cache_version, CACHE_VERSION)

  if (cache_ok) {

    heat_dt     <- raw_cache$heat_dt
    events_slim <- raw_cache$events_slim

  } else {

    load(peaks_path)      # dry_events_80/90/00/10
    load(hot_weeks_path)  # hot_weeks_80/90/00/10
    dry_events_dec <- get(paste0("dry_events_", decade))
    hot_weeks_dec  <- get(paste0("hot_weeks_",  decade))

    cell_area <- cell_area_km2()   # shared, cached, scheme-independent helper

    has_events <- vapply(dry_events_dec, function(x) is.data.frame(x$result) && nrow(x$result) > 0,
                          logical(1))
    cell_ids_with_events <- which(has_events)

    event_tables <- lapply(cell_ids_with_events, function(cid) {
      de <- dry_events_dec[[cid]]$result
      hw <- hot_weeks_dec[[cid]]$result
      data.table(
        cell_id     = cid,
        event_idx   = seq_len(nrow(de)),
        start       = de$start,
        peak        = de$peak,
        onset       = hw$onset,
        persistence = hw$persistence
      )
    })
    events_dt <- rbindlist(event_tables)
    events_dt[, area := cell_area[cell_id]]
    # NO group filtering here -- this
    # cache must serve every scheme, so filtering by whichever provider's
    # cell_group is NA happens after the cache load (section 5 below).

    expand_event <- function(cell_id, event_idx, start, peak, onset, persistence) {
      weeks  <- start:peak
      offset <- weeks - peak
      keep   <- offset >= offset_min & offset <= offset_max
      if (!any(keep)) return(NULL)
      weeks  <- weeks[keep]
      offset <- offset[keep]

      hot_onset       <- weeks[weeks %in% onset]
      hot_persistence <- weeks[weeks %in% persistence]
      if (length(hot_onset) == 0L && length(hot_persistence) == 0L) return(NULL)

      rbind(
        if (length(hot_onset) > 0L)
          data.table(cell_id = cell_id, event_idx = event_idx,
                     offset = hot_onset - peak, category = "onset"),
        if (length(hot_persistence) > 0L)
          data.table(cell_id = cell_id, event_idx = event_idx,
                     offset = hot_persistence - peak, category = "persistence")
      )
    }

    heat_dt <- rbindlist(Map(expand_event,
                              events_dt$cell_id, events_dt$event_idx,
                              events_dt$start, events_dt$peak,
                              events_dt$onset, events_dt$persistence))
    heat_dt[, area := cell_area[cell_id]]

    events_slim <- events_dt[, .(cell_id, start, peak, area)]
    saveRDS(list(heat_dt = heat_dt, events_slim = events_slim, cache_version = CACHE_VERSION),
            raw_cache_path)
  }

  # -----------------------------------------------------------------------
  # 5. Apply THIS provider's grouping (re-derived every call, cheap): join
  #    cell_group, drop cells the provider leaves unclassified, build the
  #    duration-survival curve and the per-group cell counts.
  # -----------------------------------------------------------------------
  setDT(heat_dt); setDT(events_slim)   # re-assert data.table after readRDS

  cell_group <- provider$cell_group
  heat_dt[, group := cell_group[cell_id]]
  heat_dt <- heat_dt[!is.na(group)]
  events_slim[, group := cell_group[cell_id]]
  events_slim <- events_slim[!is.na(group)]

  full_offsets <- CJ(group = provider$levels, offset = offset_min:offset_max)
  dur_dt <- events_slim[, .(area_km2 = sum(area)),
                         by = .(group, offset = pmax(start - peak, offset_min))]
  dur_dt <- merge(full_offsets, dur_dt, by = c("group", "offset"), all.x = TRUE)
  dur_dt[is.na(area_km2), area_km2 := 0]
  setorder(dur_dt, group, offset)
  dur_dt[, area_drys := cumsum(area_km2), by = group]

  # Grid-cell counts per group, for reference -- EVERY classified cell in
  # the whole grid, not just cells with a dry event this decade.
  cellcount_dt <- as.data.table(table(group = cell_group[!is.na(cell_group)]))
  setnames(cellcount_dt, "N", "n_cells")

  # -----------------------------------------------------------------------
  # 6. Merge the per-occurrence colour value onto heat_dt (see header
  #    comment) -- grouping-independent, so this section never touches
  #    `provider` or `group` at all.
  # -----------------------------------------------------------------------
  offset_diffs <- readRDS(file.path(offset_diffs_dir, sprintf("offset_diffs_%s.rds", plot_variable)))
  heat_dt <- merge(heat_dt,
                    offset_diffs[, .(cell_id, event_idx, category, offset, var_value = diff_value)],
                    by = c("cell_id", "event_idx", "category", "offset"), all.x = TRUE)
  n_unmatched <- heat_dt[is.na(var_value), .N]
  if (n_unmatched > 0L)
    message(sprintf("run_weeks_prior_peak_barplot(): %d / %d heat_dt rows (%.2f%%) had no per-occurrence diff -> NA colour",
                    n_unmatched, nrow(heat_dt), 100 * n_unmatched / nrow(heat_dt)))

  # snr diffs are in J/m^2/day (ERA5 accumulated net radiation); divide by
  # 86400 s -> W/m^2, so Delta-snr is on
  # the same footing as Delta-H (already W/m^2). EF (dimensionless) untouched.
  if (plot_variable == "snr") heat_dt[, var_value := var_value / 86400]

  # -----------------------------------------------------------------------
  # 7. Aggregate onset/persistence into a colour per offset, combine with
  #    dry_only = area_drys (cumulative survival) minus the two non-
  #    cumulative heat snapshots at that offset.
  # -----------------------------------------------------------------------
  weighted_median <- function(value, weight) {
    keep <- !is.na(value) & !is.na(weight)
    value <- value[keep]; weight <- weight[keep]
    if (length(value) == 0L) return(NA_real_)
    ord <- order(value)
    value <- value[ord]; weight <- weight[ord]
    value[which(cumsum(weight) >= sum(weight) / 2)[1]]
  }

  category_levels <- c("dry_only", "onset", "persistence")
  full_grid <- CJ(group = provider$levels, offset = offset_min:offset_max,
                   category = c("onset", "persistence"))

  heat_summary <- heat_dt[, .(area_km2 = sum(area), n_cells = uniqueN(cell_id),
                               var_change = weighted_median(var_value, area)),
                           by = .(group, offset, category)]
  heat_summary <- merge(full_grid, heat_summary, by = c("group", "offset", "category"), all.x = TRUE)
  heat_summary[is.na(area_km2), `:=`(area_km2 = 0, n_cells = 0L)]
  heat_summary[n_cells < min_cells, var_change := NA_real_]

  heat_wide <- dcast(heat_summary, group + offset ~ category, value.var = "area_km2")
  dry_only_dt <- merge(dur_dt[, .(group, offset, area_drys)], heat_wide, by = c("group", "offset"))
  dry_only_dt[, area_km2 := pmax(area_drys - onset - persistence, 0)]
  dry_only_dt[, `:=`(category = "dry_only", var_change = NA_real_)]

  plot_dt <- rbindlist(list(
    dry_only_dt[, .(group, offset, category, area_km2, var_change)],
    heat_summary[, .(group, offset, category, area_km2, var_change)]
  ))
  plot_dt[, group    := factor(group, levels = provider$levels)]
  plot_dt[, category := factor(category, levels = category_levels)]

  # -----------------------------------------------------------------------
  # 7b. Dry-event footprint stats for the panel annotation (see
  #     dry_event_stats.R): this group's share of the decade's dry-affected
  #     land, and its number of grid cells with >=1 dry event.
  # -----------------------------------------------------------------------
  dry_stats <- compute_dry_event_stats(provider, decade, peaks_path = peaks_path)
  cellcount_dt <- merge(cellcount_dt, dry_stats[, .(group, pct_dry_area, n_cells_dry)],
                         by = "group", all.x = TRUE)
  cellcount_dt[, label := format_dry_event_label(pct_dry_area, n_cells_dry)]

  # -----------------------------------------------------------------------
  # 7c. Panel layout -- the scheme-specific part (ordering/isolation is a
  #     driver concern, not the provider's).
  # -----------------------------------------------------------------------
  group_size_dt <- dur_dt[, .(max_area = max(area_drys)), by = group]

  group_order_resolved <- if (is.function(group_order)) {
    group_order(dur_dt)
  } else {
    group_order %||% provider$levels
  }
  stopifnot(setequal(group_order_resolved, provider$levels))

  panel_labels_resolved <- panel_labels %||% provider$labels
  panel_labeller <- as_labeller(panel_labels_resolved[group_order_resolved])

  row_of_group <- ceiling(seq_along(group_order_resolved) / groups_per_row)
  n_rows <- max(row_of_group)

  plot_dt[, group      := factor(group, levels = group_order_resolved)]
  cellcount_dt[, group := factor(group, levels = group_order_resolved)]

  if (shared_y_axis) {
    global_max      <- max(group_size_dt$max_area)
    global_exponent <- floor(log10(global_max))
  }

  # -----------------------------------------------------------------------
  # 8. Plot.
  # -----------------------------------------------------------------------
  var_lim <- max(abs(plot_dt$var_change), na.rm = TRUE)
  var_fill_labels <- if (var_lim >= 1e4) {
    scales::label_number(scale_cut = scales::cut_short_scale())
  } else {
    scales::label_number(accuracy = 10^(floor(log10(var_lim)) - 1))
  }
  fill_name <- if (plot_variable == "EF") {
    bquote(Delta * EF)
  } else {
    bquote(Delta * .(plot_variable) ~ "(W/m"^2 * ")")
  }

  superscript_digits <- c("0" = "⁰", "1" = "¹", "2" = "²", "3" = "³",
                           "4" = "⁴", "5" = "⁵", "6" = "⁶", "7" = "⁷",
                           "8" = "⁸", "9" = "⁹", "-" = "⁻")
  to_superscript <- function(n) paste(superscript_digits[strsplit(as.character(n), "")[[1]]], collapse = "")
  exponent_label <- function(exponent) paste0("×10", to_superscript(exponent))

  make_row_plot <- function(row_groups, show_x_axis, show_exponent, row_exponent) {
    row_plot_dt      <- plot_dt[group %in% row_groups]
    row_cellcount_dt <- cellcount_dt[group %in% row_groups]
    scale_factor     <- 10^row_exponent
    # group must be a factor with the SAME levels (group_order_resolved) as
    # row_plot_dt/row_cellcount_dt -- ggplot2 pools each layer's facet levels
    # when laying out panels, and a plain character column here would
    # override the intended panel order.
    exponent_dt <- data.table(group = factor(row_groups[1], levels = group_order_resolved),
                               label = if (show_exponent) exponent_label(row_exponent) else "")

    p <- ggplot(row_plot_dt, aes(x = offset, y = area_km2, fill = var_change, group = category)) +
      geom_col(position = position_stack(reverse = TRUE), width = 1,
               colour = "grey30", linewidth = 0.1) +
      geom_text(data = row_cellcount_dt, aes(x = -Inf, y = Inf, label = label),
                inherit.aes = FALSE, hjust = -0.05, vjust = 2.8, size = 2.9) +
      geom_text(data = exponent_dt, aes(x = -Inf, y = Inf, label = label),
                inherit.aes = FALSE, hjust = 1.05, vjust = -0.6, size = 3.7) +
      scale_fill_scico(palette = "bam", direction = scico_direction, midpoint = 0, na.value = "grey70",
                        limits = c(-var_lim, var_lim), name = fill_name,
                        labels = var_fill_labels,
                        guide = guide_colorbar(title.position = "top", title.hjust = 0.5,
                                               barwidth = unit(8, "cm"), barheight = unit(0.4, "cm"))) +
      scale_x_continuous(breaks = seq(offset_min, offset_max, by = 10)) +
      scale_y_continuous(labels = function(x) sprintf("%.1f", x / scale_factor),
                          expand = expansion(mult = c(0, 0.05))) +
      facet_wrap(~group, ncol = groups_per_row, labeller = panel_labeller) +
      labs(x = if (show_x_axis) "Weeks before dryness peak" else NULL,
           y = "Area affected (km²)") +
      theme_minimal(base_size = 13) +
      theme(panel.grid.minor = element_blank(),
            strip.text = element_text(face = "bold"),
            panel.spacing = unit(1.2, "lines"),
            plot.margin = margin(t = 14, r = 5.5, b = 5.5, l = 5.5),
            legend.position = "bottom",
            axis.text.x  = if (show_x_axis) element_text() else element_blank(),
            axis.ticks.x = if (show_x_axis) element_line() else element_blank())

    if (shared_y_axis) {
      p <- p + coord_cartesian(ylim = c(0, global_max), clip = "off")
    } else {
      p <- p + coord_cartesian(clip = "off")
    }
    p
  }

  row_plots <- lapply(seq_len(n_rows), function(r) {
    row_groups <- group_order_resolved[row_of_group == r]
    if (shared_y_axis) {
      make_row_plot(row_groups, show_x_axis = (r == n_rows), show_exponent = (r == 1),
                    row_exponent = global_exponent)
    } else {
      row_max <- max(group_size_dt[group %in% row_groups, max_area])
      make_row_plot(row_groups, show_x_axis = (r == n_rows), show_exponent = TRUE,
                    row_exponent = floor(log10(row_max)))
    }
  })

  shared_legend <- get_legend(row_plots[[1]] + theme(legend.position = "bottom"))
  row_plots_nolegend <- lapply(row_plots, function(p) p + theme(legend.position = "none"))
  body <- plot_grid(plotlist = row_plots_nolegend, ncol = 1, align = "v", axis = "lr")

  plot_title <- plot_title %||% sprintf(
    "Dry-event duration survival and concurrent heat\nby weeks before peak (%s-%s) — coloured by Δ%s",
    as.numeric(paste0("20", decade)), as.numeric(paste0("20", decade)) + 9, plot_variable)
  caption_text <- caption_text %||% paste0(
    "Bar height = area of dry events lasting at least |offset| weeks (survival curve). Grey = dry, no heat; ",
    "coloured = heat onset (lower) / persistence (upper) that week, area-weighted median change. ",
    if (shared_y_axis) "All panels share one y-axis (x10^n multiplier top-left). "
    else sprintf("Rows are grouped by area affected (top = largest, bottom = smallest); each row has its own y-axis scale. "),
    sprintf("Panel top-left: that %s's share of the decade's dry-affected land, and n grid cells with a dry event. See dry_event_stats.R.",
            group_axis_label))

  title_grob <- ggdraw() + draw_label(plot_title, fontface = "bold", size = 15)

  fig_width <- fig_width %||% (3.5 * groups_per_row + 2)
  body_in   <- row_height_in * n_rows
  cap_wrapped <- strwrap(caption_text, width = round(fig_width * 11))
  caption_in  <- 0.35 + 0.16 * length(cap_wrapped)
  caption_grob <- ggdraw() +
    draw_label(paste(cap_wrapped, collapse = "\n"), size = 8.3, fontface = "italic", lineheight = 1.15)

  p_final <- plot_grid(title_grob, body, shared_legend, caption_grob,
                        ncol = 1, rel_heights = c(title_in, body_in, legend_in, caption_in))

  out_path_fig <- out_path_fig %||%
    file.path(fig_dir, sprintf("weeks_prior_peak_barplot_%s_%s.png", provider$scheme, plot_variable))
  ggsave(out_path_fig, plot = p_final, width = fig_width,
         height = body_in + title_in + legend_in + caption_in, dpi = 300, bg = "white")

  cat("Script completed successfully!\n")
  cat(sprintf("Displayed all %d %s groups in %d row(s)\n", length(group_order_resolved), provider$scheme, n_rows))
  cat(sprintf("Output saved to: %s\n", out_path_fig))

  # -----------------------------------------------------------------------
  # 9. Extraction -- for each group, the share of the CURRENTLY DROUGHT-AFFECTED area
  #    (area_drys at that week) that is only-dry vs hot-dry, at 10/5/0
  #    weeks before the dryness peak. A composition of the drought-affected
  #    area, NOT a fraction of regional land (per-event basis, so
  #    only_dry_pct + hot_dry_pct = 100% at every offset).
  # -----------------------------------------------------------------------
  area_extract <- NULL
  if (!(length(out_path_csv) == 1 && is.na(out_path_csv))) {
    region_label_resolved <- region_label_map %||% provider$labels

    extract_offsets <- c(-10, -5, 0)
    comp <- dcast(plot_dt[offset %in% extract_offsets], group + offset ~ category, value.var = "area_km2")
    comp <- merge(comp, dur_dt[offset %in% extract_offsets, .(group, offset, area_drys)],
                  by = c("group", "offset"))
    comp[, `:=`(
      only_dry_km2 = dry_only,
      hot_dry_km2  = onset + persistence,
      region    = factor(region_label_resolved[as.character(group)], levels = region_label_resolved),
      timepoint = fcase(offset == -10, "10 weeks before peak",
                        offset ==  -5, "5 weeks before peak",
                        offset ==   0, "at dryness peak"))]
    comp[, `:=`(only_dry_pct = 100 * only_dry_km2 / area_drys,
                hot_dry_pct  = 100 * hot_dry_km2  / area_drys)]
    comp[, .ord := match(group, group_order_resolved)]
    setorder(comp, .ord, -offset)

    area_extract <- comp[, .(group, region, timepoint, weeks_before_peak = -offset,
                              area_drys_km2 = area_drys,
                              only_dry_km2, only_dry_pct, hot_dry_km2, hot_dry_pct)]
    setnames(area_extract, "group", class_col_name)

    out_path_csv <- out_path_csv %||%
      file.path(fig_dir, sprintf("weeks_prior_peak_area_pct_by_%s.csv", provider$scheme))
    write.csv(area_extract, out_path_csv, row.names = FALSE)

    cat("\n--- % of drought-affected area that is only-dry vs hot-dry ---\n")
    print(area_extract[, .(region, timepoint,
                            only_dry_pct = round(only_dry_pct, 1),
                            hot_dry_pct  = round(hot_dry_pct, 1))], row.names = FALSE)
    cat(sprintf("\nFull table (incl. km²) written to: %s\n", out_path_csv))
  }

  invisible(list(plot_dt = plot_dt, dur_dt = dur_dt, cellcount_dt = cellcount_dt,
                 area_extract = area_extract, group_order = group_order_resolved,
                 n_rows = n_rows, p_final = p_final, out_path_fig = out_path_fig))
}
