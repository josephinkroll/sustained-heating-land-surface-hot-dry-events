# paths: analysis/paths.env (run from the repository root, or set CDH_ROOT)
source(file.path(Sys.getenv("CDH_ROOT", "."), "analysis", "cdh_config.R"))
library(terra)
library(data.table)
library(ggplot2)
library(scico)
library(scales)

source(file.path(cdh$code_dir, "5_grouped_analyses/shared/grouping_schemes.R"))
source(file.path(cdh$code_dir, "5_grouped_analyses/shared/dry_event_stats.R"))

`%||%` <- function(x, y) if (is.null(x)) y else x

# =============================================================================
# dry_peak_lineplots_core.R -- per-group line graphs of percentile
# trajectories in the weeks leading up to a dry-event peak, parameterized by
# a group provider (grouping_schemes.R).
#
# For every dry-event peak (peak week + up to n_lag-1 preceding weeks), the
# lookback window is pulled from the percentile fields of 5 variables (soil
# moisture, T2m max, net radiation, evaporative fraction, sensible heat) --
# all percentile-transformed (0-100), so they share one y-axis. Events are
# pooled PER-EVENT (not per-cell) and AREA-weighted; a weighted median + IQR
# across pooled events is plotted per group, per lag.
#
# ONE STANDALONE PNG PER GROUP (not a faceted multi-panel grid like
# weeks_prior_peak_barplot) -- so there is no row/shared-scale layout
# dimension here.
#
# CACHE: the expensive raw per-event, per-lag extraction (section 3) is
# cached PER (variable, run_tag) ONLY, keyed by cell_id rather than having
# the group baked in -- one cache per variable/run_tag serves every scheme
# (dryness, PFT). Group membership is joined and NA-filtered after loading,
# like weeks_prior_peak's heat_dt/events_slim split. Cache file:
# dry_peak_raw_events_<var>_<run_tag>.rds.
# =============================================================================

safe_name <- function(x) gsub("[^A-Za-z0-9]+", "_", x)

DEFAULT_VAR_DEFS <- local({
  batlow_cat <- scico(5, palette = "batlow", categorical = TRUE)
  list(
    list(key = "SM", label = "Soil Moisture",         dir = "era5land_sm", prefix = "SM_pct",      color = batlow_cat[1]),
    list(key = "T",  label = "Temperature (2m max)",   dir = "t2m_max",     prefix = "t2m_max_pct", color = batlow_cat[2]),
    list(key = "NR", label = "Net Radiation",          dir = "net_rad",     prefix = "snr_pct",     color = batlow_cat[3]),
    list(key = "EF", label = "Evaporative Fraction",   dir = "gleam42a_ef", prefix = "ef_pct",      color = batlow_cat[4]),
    list(key = "H",  label = "Sensible Heat Flux",     dir = "gleam42a_H",  prefix = "H_pct",       color = batlow_cat[5])
  )
})

run_dry_peak_lineplots <- function(
    provider,
    var_defs                 = DEFAULT_VAR_DEFS,
    n_lag                    = 50,      # peak week (lag 0) + n_lag-1 preceding weeks -- EXTRACTION window, don't shrink just to zoom a plot in (see plot_lag_max)
    use_decades               = c("10"),
    use_area_weighting        = TRUE,
    use_event_duration_mask   = TRUE,
    plot_lag_max              = 7,      # weeks before peak actually PLOTTED (<= n_lag-1); doesn't touch extraction/caching
    group_axis_label          = "group",       # e.g. "long-term dryness class" / "PFT class" -- generic caption wording
    panel_title_fn            = NULL,          # function(code) -> plot title string. NULL -> generic default
    file_stem_fn              = NULL,          # function(code) -> COMPLETE filename-safe stem (no ".png"). NULL -> a default that dedupes when a scheme's code and label are identical (dryness/PFT), or joins "<code>_<label>" when they differ
    base_ts                   = cdh$weekly_dir,
    peaks_path                = file.path(cdh$rdata_dir, "dry_peaks_80_90_00_10.RData"),
    rdata_out                 = cdh$rdata_dir,
    fig_dir_base              = cdh$fig_dir,
    use_cache                 = TRUE
) {
  var_order  <- vapply(var_defs, `[[`, "", "label")
  var_colors <- setNames(vapply(var_defs, `[[`, "", "color"), var_order)

  run_tag <- sprintf("decade%s%s%s", paste(use_decades, collapse = ""),
                      if (use_area_weighting) "_areaweighted" else "_unweighted",
                      if (use_event_duration_mask) "_durmask" else "")
  plot_tag <- if (plot_lag_max < n_lag - 1) sprintf("%s_win%d", run_tag, plot_lag_max) else run_tag
  fig_out <- file.path(fig_dir_base, sprintf("%s_dry_peak_lineplots_%s", provider$scheme, plot_tag))
  dir.create(fig_out, recursive = TRUE, showWarnings = FALSE)
  cat("[", provider$scheme, "] Run tag:", run_tag, " | plot tag:", plot_tag, " -> figures in", fig_out, "\n")

  # -----------------------------------------------------------------------
  # 1. Dry-event peaks -> a group-AGNOSTIC events table (cell_id, peak,
  #    start, duration, area_km2). Group membership is applied later so
  #    every downstream cache stays reusable across schemes.
  # -----------------------------------------------------------------------
  cell_area_vec <- cell_area_km2()

  e <- new.env()
  load(peaks_path, envir = e)
  decade_objs_all <- mget(paste0("dry_events_", c("80", "90", "00", "10")), envir = e)
  names(decade_objs_all) <- c("80", "90", "00", "10")
  decade_objs <- decade_objs_all[use_decades]
  rm(decade_objs_all)

  build_events <- function(evlist, cell_area_vec, n_lag) {
    has_ev <- vapply(evlist, function(x) is.data.frame(x$result) && nrow(x$result) > 0, logical(1))
    sub    <- evlist[has_ev]
    cell_ids <- unlist(lapply(sub, function(x) rep(x$cell_id, nrow(x$result))), use.names = FALSE)
    peaks    <- unlist(lapply(sub, function(x) x$result$peak),  use.names = FALSE)
    starts   <- unlist(lapply(sub, function(x) x$result$start), use.names = FALSE)
    dt <- data.table(cell_id = cell_ids, peak = peaks, start = starts)
    dt[, duration := peak - start]   # weeks from dry onset to peak; lag L is "in-event" for this event iff L <= duration
    dt[, area_km2 := cell_area_vec[cell_id]]
    n_total <- nrow(dt)
    dt <- dt[peak >= n_lag]   # need n_lag-1 weeks before peak, within the same decade file (group-independent, so kept pre-cache)
    n_final <- nrow(dt)
    cat(sprintf("  events: %d total | %d after edge-effect filter (dropped %d)\n",
                n_total, n_final, n_total - n_final))
    cat(sprintf("  event duration (peak-start): median %.0f weeks, max %d weeks, %.1f%% last only 1 week (start==peak)\n",
                median(dt$duration), max(dt$duration), 100 * mean(dt$duration == 0)))
    dt
  }

  cat("Building per-decade event tables (decades used:", paste(use_decades, collapse = ", "), "):\n")
  events_by_decade <- lapply(names(decade_objs), function(d) {
    cat(" decade", d, "\n")
    build_events(decade_objs[[d]], cell_area_vec, n_lag)
  })
  names(events_by_decade) <- names(decade_objs)
  rm(decade_objs); gc()

  all_events_raw <- rbindlist(events_by_decade, idcol = "decade")

  # Group membership applied here (not baked into the cache above) -- an
  # event whose cell the provider leaves unclassified is dropped for THIS
  # scheme's summary/plots without invalidating the cache for other schemes.
  all_events <- copy(all_events_raw)
  all_events[, group := provider$cell_group[cell_id]]
  n_before_group <- nrow(all_events)
  all_events <- all_events[!is.na(group)]
  cat(sprintf("Total usable dry-peak events pooled across decades used: %d (%d before %s-group filter)\n",
              nrow(all_events), n_before_group, provider$scheme))
  # order() on the character `group` column would sort lexicographically
  # ("1","10","11",...) rather than in provider$levels' intended order (e.g.
  # numeric codes 1..n) -- order by POSITION in provider$levels instead.
  events_per_group <- all_events[, .N, by = group]
  events_per_group <- events_per_group[order(match(group, provider$levels))]
  print(events_per_group)

  # -----------------------------------------------------------------------
  # Weighted quantile (25th / 50th / 75th at once) -- group-agnostic.
  # -----------------------------------------------------------------------
  weighted_quantile3 <- function(x, w) {
    if (length(x) == 0) return(list(p25 = NA_real_, median = NA_real_, p75 = NA_real_))
    if (length(x) == 1) return(list(p25 = x[1],       median = x[1],       p75 = x[1]))
    ord <- order(x)
    xs <- x[ord]; ws <- w[ord]
    cw <- (cumsum(ws) - 0.5 * ws) / sum(ws)
    v <- approx(cw, xs, xout = c(0.25, 0.5, 0.75), rule = 2)$y
    list(p25 = v[1], median = v[2], p75 = v[3])
  }

  # -----------------------------------------------------------------------
  # 2. Extract the n_lag-week window per event, per variable, per decade
  #    used, cache the raw per-event table (cell_id-keyed, group-agnostic),
  #    then apply THIS provider's grouping before aggregating.
  # -----------------------------------------------------------------------
  summary_list <- list()

  for (vd in var_defs) {
    cat("\n=== Variable:", vd$label, "===\n")

    raw_cache_path <- file.path(rdata_out, sprintf("dry_peak_raw_events_%s_%s.rds", vd$key, run_tag))

    full <- NULL
    if (use_cache && file.exists(raw_cache_path)) {
      cat("  loading cached raw events:", raw_cache_path, "\n")
      full <- tryCatch(readRDS(raw_cache_path), error = function(e) {
        cat("  WARNING: cache file unreadable (", conditionMessage(e), "), re-extracting instead\n")
        NULL
      })
    }
    if (is.null(full)) {
      var_long <- vector("list", length(use_decades))
      names(var_long) <- use_decades

      for (d in use_decades) {
        ev <- events_by_decade[[d]]   # group-agnostic: every event past the edge-effect filter, any scheme
        if (nrow(ev) == 0) next
        f <- file.path(base_ts, vd$dir, paste0(vd$prefix, "_", d, ".nc"))
        cat("  reading", f, "...\n")
        r <- rast(f)
        M <- values(r)
        rm(r)

        n <- nrow(ev)
        valmat <- matrix(NA_real_, nrow = n, ncol = n_lag)
        for (L in 0:(n_lag - 1)) {
          time_idx <- ev$peak - L
          valmat[, L + 1] <- M[cbind(ev$cell_id, time_idx)]
        }
        rm(M)

        if (use_event_duration_mask) {
          valid <- outer(ev$duration, 0:(n_lag - 1), FUN = ">=")   # n x n_lag
          valmat[!valid] <- NA
        }

        var_long[[d]] <- data.table(
          cell_id = rep(ev$cell_id, times = n_lag),
          lag     = rep(0:(n_lag - 1), each = n),
          value   = as.vector(valmat),
          weight  = rep(ev$area_km2, times = n_lag)
        )
        rm(valmat); gc()
      }

      full <- rbindlist(var_long)
      rm(var_long); gc()
      full <- full[!is.na(value)]

      tmp_path <- paste0(raw_cache_path, ".tmp")
      saveRDS(full, tmp_path)
      file.rename(tmp_path, raw_cache_path)
      cat("  cached raw events to", raw_cache_path, "\n")
    }

    full[, group := provider$cell_group[cell_id]]
    full <- full[!is.na(group)]

    agg <- full[, {
      wq <- weighted_quantile3(value, weight)
      list(median = wq$median, p25 = wq$p25, p75 = wq$p75,
           median_unw = median(value),
           p25_unw    = quantile(value, 0.25, names = FALSE),
           p75_unw    = quantile(value, 0.75, names = FALSE),
           n = .N, total_area_km2 = sum(weight))
    }, by = .(group, lag)]
    agg[, variable := vd$key]
    agg[, var_label := vd$label]
    summary_list[[vd$key]] <- agg
    rm(full); gc()
  }

  summary_dt <- rbindlist(summary_list)
  summary_dt[, var_label := factor(var_label, levels = var_order)]
  summary_dt[, x := -lag]

  summary_path <- file.path(rdata_out, sprintf("%s_dry_peak_var_lag_pct_summary_%s.rds", provider$scheme, run_tag))
  saveRDS(summary_dt, summary_path)
  saveRDS(events_per_group, file.path(rdata_out, sprintf("%s_dry_peak_event_counts_%s.rds", provider$scheme, run_tag)))
  cat("\nSaved summary table to", summary_path, "\n")
  cat("(median/p25/p75 columns are area-weighted; *_unw columns are the unweighted equivalent, kept for reference)\n")

  decade_label <- c("80" = "1980-1989", "90" = "1990-1999", "00" = "2000-2009", "10" = "2010-2019")
  period_str   <- paste(decade_label[use_decades], collapse = ", ")

  # -----------------------------------------------------------------------
  # 3. No group exclusion -- every level in provider$levels is always
  #    plotted. Dry-event footprint (% of that decade's dry-affected land +
  #    n cells with a dry event) pulled purely for subtitle annotation.
  # -----------------------------------------------------------------------
  dry_stats <- compute_dry_event_stats(provider, use_decades, peaks_path = peaks_path)
  dry_stats[, decade_label_line := sprintf("%s: %s", decade,
                                            format_dry_event_label(pct_dry_area, n_cells_dry))]
  dry_footprint_note <- dry_stats[, .(note = paste(decade_label_line, collapse = "\n")), by = group]

  # -----------------------------------------------------------------------
  # 4. One line graph per group -- one standalone PNG per level of
  #    provider$levels, never filtered.
  # -----------------------------------------------------------------------
  file_stem_fn <- file_stem_fn %||% function(code) {
    label <- provider$labels[[code]]
    if (identical(as.character(code), as.character(label))) safe_name(code)
    else paste0(safe_name(code), "_", safe_name(label))
  }
  panel_title_fn <- panel_title_fn %||% function(code) sprintf("%s: %s", group_axis_label, provider$labels[[code]])

  x_step   <- if (plot_lag_max <= 14) 1 else 7
  x_breaks <- seq(-plot_lag_max, 0, x_step)
  window_note <- if (plot_lag_max < n_lag - 1) sprintf(", last %d weeks", plot_lag_max) else ""

  fmt_n_one <- scales::label_number(scale_cut = scales::cut_short_scale(), accuracy = 1)
  fmt_n <- function(n) vapply(n, function(x) if (x <= 0) "0" else fmt_n_one(x), character(1))
  event_counts_at_breaks <- all_events[, {
    n_vec <- vapply(-x_breaks, function(L) sum(duration >= L), integer(1))
    list(x = x_breaks, n_events = n_vec)
  }, by = group]
  event_counts_at_breaks[, n_label := fmt_n(n_events)]

  out_paths <- character(0)
  for (g in provider$levels) {
    d <- summary_dt[group == g & lag <= plot_lag_max]
    n_ev_vec <- events_per_group[group == g, N]
    n_ev <- if (length(n_ev_vec) > 0) n_ev_vec else 0L
    label_d <- event_counts_at_breaks[group == g]
    footprint_note_vec <- dry_footprint_note[group == g, note]
    footprint_note <- if (length(footprint_note_vec) > 0) footprint_note_vec else ""
    plot_title <- panel_title_fn(g)

    if (nrow(d) == 0) {
      p <- ggplot() +
        annotate("text", x = -plot_lag_max / 2, y = 50,
                 label = sprintf("No dry-peak events with a full lookback window\nfor this %s in the selected decade(s)", group_axis_label),
                 size = 4.2, color = "grey40") +
        scale_x_continuous(breaks = x_breaks) +
        coord_cartesian(xlim = c(-plot_lag_max, 0), ylim = c(0, 100), clip = "off") +
        labs(title = plot_title,
             subtitle = sprintf("n = 0 dry-peak events (%s)%s\n%s", period_str, window_note, footprint_note),
             x = "Weeks before dryness peak", y = "Percentile") +
        theme_minimal(base_size = 13) +
        theme(plot.title = element_text(face = "bold"),
              plot.subtitle = element_text(margin = margin(b = 12)),
              panel.grid = element_blank(),
              plot.background = element_rect(fill = "white", color = NA),
              panel.background = element_rect(fill = "white", color = NA))
    } else {
      p <- ggplot(d, aes(x = x, y = median, color = var_label, fill = var_label)) +
        geom_ribbon(aes(ymin = p25, ymax = p75), alpha = 0.20, color = NA) +
        geom_line(linewidth = 1.15) +
        geom_vline(xintercept = 0, linetype = "dashed", color = "grey35", linewidth = 0.4) +
        geom_hline(yintercept = 50, linetype = "dotted", color = "grey60", linewidth = 0.4) +
        geom_text(data = label_d, aes(x = x, y = 106, label = n_label),
                  inherit.aes = FALSE, size = 3.1, color = "grey35", vjust = 0) +
        scale_color_manual(values = var_colors, name = NULL) +
        scale_fill_manual(values = var_colors, name = NULL) +
        scale_x_continuous(breaks = x_breaks) +
        coord_cartesian(ylim = c(0, 100), clip = "off") +
        labs(title = plot_title,
             subtitle = sprintf("n = %s dry-peak events (%s), area-weighted%s\n%s",
                                 format(n_ev, big.mark = ","), period_str, window_note, footprint_note),
             x = "Weeks before dryness peak",
             y = "Percentile",
             caption = sprintf("Numbers above the axis: events whose dry spell (start→peak) still reaches that lag, i.e. contributing to that tick's median/IQR.\nSubtitle's dry-affected-land %% / cell count: this %s's decade-specific dry-event footprint (all %d %s groups shown, no exclusion filter).",
                                group_axis_label, length(provider$levels), provider$scheme)) +
        theme_minimal(base_size = 13) +
        theme(legend.position = "bottom",
              plot.title = element_text(face = "bold"),
              plot.subtitle = element_text(margin = margin(b = 22)),
              plot.caption = element_text(hjust = 0, color = "grey40", size = 8.5, margin = margin(t = 8)),
              panel.grid.minor = element_blank(),
              plot.margin = margin(t = 18, r = 12, b = 5.5, l = 5.5),
              plot.background = element_rect(fill = "white", color = NA),
              panel.background = element_rect(fill = "white", color = NA),
              legend.background = element_rect(fill = "white", color = NA))
    }

    fname <- file.path(fig_out, sprintf("%s.png", file_stem_fn(g)))
    ggsave(fname, p, width = 9.5, height = 5.5, dpi = 250, bg = "white")
    out_paths <- c(out_paths, fname)
    cat("saved", fname, "\n")
  }

  cat("\nALL DONE.\n")
  invisible(list(summary_dt = summary_dt, events_per_group = events_per_group,
                 dry_stats = dry_stats, out_paths = out_paths, fig_out = fig_out))
}
