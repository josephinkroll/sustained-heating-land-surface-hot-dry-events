# paths: analysis/paths.env (run from the repository root, or set CDH_ROOT)
source(file.path(Sys.getenv("CDH_ROOT", "."), "analysis", "cdh_config.R"))
library(vioplot)
library(fields)

source(file.path(cdh$code_dir, "5_grouped_analyses/diff_var_distributions/ridgeline_diff_vars_core.R"))

# =============================================================================
# violin_split_diff_vars_core.R -- split violins per group, with onset drawn
# as the LEFT half of each group's violin and persistence as the RIGHT half
# (2026-09-16, user request). Uses the `vioplot` package (base R graphics,
# `side = "left"/"right"`), not ggplot2.
#
# COMBINED-PANEL LAYOUT (2026-09-17 revision): ONE PNG per scheme (not one
# per variable) -- snr on top, EF in the middle, H on the bottom, stacked in
# a shared x-axis, since all three variables pool the exact same groups in
# the exact same order. Group name + detail text is drawn ONCE, under the
# bottom (H) panel only -- NOT repeated per panel. Replaces the earlier
# one-file-per-variable design entirely. (No colorbar anymore as of the
# 2026-09-16 "NO FILL COLOR / NO COLORBAR" revision below.)
#
# AREA-WEIGHTING SCOPE (2026-09-16 revision, user request -- read this before
# changing what is/isn't weighted): earlier versions of this core tried to
# make the violin SHAPE itself area-weighted (weighted-bootstrap resampling
# into vioplot(), since vioplot() has no working way to accept cos(lat)
# weights directly -- confirmed by reading vioplot 0.4.0's source: its own
# argument-catching logic, `datas <- list(x, ...)` when x is not a list,
# swallows an extra `weights=` argument as a SECOND GROUP's data instead of
# forwarding it to sm::sm.density()). That resampling trick was DROPPED, not
# because it was wrong as an approximation (it was checked against
# weighted_quantile() and matched to within 0.0005), but because the user
# decided the shape should show the actual per-CELL distribution, unweighted
# -- area-weighting is now confined to ONE place: the median dot + IQR bar
# (see MEDIAN/IQR MARKS below). This is a deliberate split, not an oversight:
#   - violin SHAPE: raw, unweighted `d$value` straight into vioplot() --
#     every grid cell counts once, regardless of its real-world area.
#   - median dot / IQR bar: the ONE place still using weighted_quantile()
#     (cos(lat)-weighted) -- these two marks are meant to answer "what is
#     the true area-weighted central tendency", a different question from
#     "what does the per-cell distribution look like".
#
# EMPTY GROUPS/SIDES: a side with fewer than 2 finite cells is skipped (no vioplot call, which
# would error or degenerate on too little data) and rendered as a "no data"
# text label instead of silently vanishing.
#
# MEDIAN/IQR MARKS (2026-09-16 revision): vioplot's own drawRect=TRUE overlay
# draws the median point and IQR line AT THE CENTERLINE (`at[i]`) regardless
# of side="left"/"right" -- confirmed in the source (points()/lines() always
# at `at[i]`, never offset by side) -- so onset's and persistence's marks
# landed exactly on top of each other, each also covered by the OTHER side's
# violin polygon depending on draw order. Fixed by turning vioplot's overlay
# off (drawRect=FALSE) and drawing our own median dot + IQR bar manually,
# offset by `mark_offset` into each side's own half, in a separate pass AFTER
# every violin for that PNG is drawn (so neither side's polygon can ever
# paint over the other's marks, regardless of draw order) -- and using the
# EXACT weighted quantiles (weighted_quantile()). As of the
# AREA-WEIGHTING SCOPE revision above, this is the ONLY area-weighted
# element left in this figure -- the violin body it sits on top of is now
# unweighted.
#
# NO FILL COLOR / NO COLORBAR (2026-09-16 revision): violins were previously
# filled by their group's weighted median on the scico "bam" palette, with a
# per-panel colorbar to its right. Dropped at user request -- the median dot
# drawn on top of every half already shows that same value exactly, so the
# fill color was redundant with it. Violins are now a flat neutral gray
# (col = "gray85") regardless of value or side, and the colorbar column/
# layout cell is gone entirely (single-column layout now, one region per
# panel instead of two).
#
# NO SIGNIFICANCE TESTING (2026-09-29 revision, user request, removes the
# 2026-09-17 CLD design entirely): the compact-letter-display significance
# test (BH-adjusted pairwise Mann-Whitney U / Wilcoxon rank-sum on each
# group's raw per-cell values, one letter alphabet per week_type) was
# dropped -- every grid cell was being treated as an independent sample,
# which isn't true (neighbouring cells are spatially autocorrelated), so the
# test's nominal sample size (thousands of cells per group) overstated the
# real, much smaller effective sample size and made the letters
# unreliable/misleading rather than informative. No replacement test put in
# its place. This removed: the `sig_alpha` parameter, the
# `source(boxplot_hot_week_frac_core.R)` dependency (only ever used here for
# its `compact_letters()`), the per-panel letter row (and the margin/layout
# constants that made room for it), `raw_list` (was only populated to feed
# the CLD, nothing else read it), and the "shared letter = not significantly
# different" half of the top-panel subtitle (the "Left = onset / Right =
# persistence" half stays, since that describes the split itself, not the
# test).
# =============================================================================

run_violin_split_diff_vars <- function(
    provider,
    decade           = "10",
    var_order        = c("snr", "EF", "H"),
    var_titles       = c(snr = "Δsnr [W m⁻²]", EF = "ΔEF [dimensionless]",
                          H = "ΔH [W m⁻²]"),
    diff_files       = DEFAULT_DIFF_FILES,
    group_order      = NULL,        # character vector of provider codes, LEFT-to-right x-axis order. NULL -> provider$levels as-is
    mark_offset      = 0.14,        # how far each side's median/IQR mark sits from the centerline, in x-axis units
    detail_wrap_width = 16,
    grid_ref_file    = cdh$grid_file,
    peaks_path       = file.path(cdh$rdata_dir, "dry_peaks_80_90_00_10.RData"),
    out_dir          = cdh$fig_dir,
    out_filename_fn  = NULL
) {
  stopifnot(length(decade) == 1)
  group_order <- group_order %||% provider$levels
  stopifnot(setequal(group_order, provider$levels))

  out_filename_fn <- out_filename_fn %||% function() sprintf("%s_violin_2010s_split.png", provider$scheme)

  # -----------------------------------------------------------------------
  # 1. Grid geometry + group membership + x-axis labels.
  # -----------------------------------------------------------------------
  cat("Reading grid geometry...\n")
  nc_grid <- nc_open(grid_ref_file)
  lon <- ncvar_get(nc_grid, "lon"); lat <- ncvar_get(nc_grid, "lat")
  nc_close(nc_grid)
  n_lon <- length(lon)
  cell_weight <- rep(cos(lat * pi / 180), each = n_lon)

  group_vec <- provider$cell_group
  stopifnot(length(cell_weight) == length(group_vec))
  group_label_lookup <- provider$labels

  dry_stats <- compute_dry_event_stats(provider, decade, peaks_path = peaks_path)
  group_detail_lookup <- setNames(vapply(provider$levels, function(g) {
    row <- dry_stats[dry_stats$group == g, ]
    format_dry_event_label(row$pct_dry_area, row$n_cells_dry)
  }, character(1)), provider$levels)
  cat(sprintf("Showing all %d %s groups (no exclusion filter).\n", length(provider$levels), provider$scheme))

  group_levels_lab <- unname(group_label_lookup[group_order])
  n_groups    <- length(group_order)
  name_wrap_w <- max(10, floor(90 / n_groups))
  fig_width   <- max(12, 1.8 * n_groups)
  wrapped_name   <- lapply(group_levels_lab, function(s) strwrap(s, width = name_wrap_w))
  wrapped_detail <- lapply(group_detail_lookup[group_order], function(s) strwrap(s, width = detail_wrap_width))
  # Each wrapped row is rendered via its OWN mtext() call (bold name rows,
  # grey detail rows below them -- see make_and_save), never an embedded "\n"
  # in one call. Confirmed necessary, not a style preference: mtext()'s
  # `line=` anchors the LAST row of a multi-line ("\n") string, not the
  # first, with earlier rows extending upward from there -- the opposite of
  # what a naive "line = top position" reading suggests. That made a name
  # block and the detail block below it creep into each other regardless of
  # how much `line=` gap was added between their two mtext() calls, since
  # the gap calculation assumed first-row anchoring. One mtext() call per
  # row sidesteps the ambiguity entirely: each call places exactly one line,
  # positioned by simple, predictable arithmetic (start + (row-1)*row_height).
  name_n_lines   <- vapply(wrapped_name, length, integer(1))
  detail_n_lines <- vapply(wrapped_detail, length, integer(1))

  # Margin layout constants -- computed ONCE here (not per panel, and not a
  # fixed constant) because the required bottom margin for the shared
  # name/detail block depends on max(name_n_lines)/max(detail_n_lines),
  # which varies a lot by scheme: dryness's 4 short codes wrap to 1 line
  # each, but a scheme with much longer names could wrap to many more lines
  # at a narrower per-group wrap width. A FIXED mar[1] tuned against one
  # scheme risks being too short for another -- confirmed directly against
  # a saved PNG's pixels in an earlier revision, not just eyeballed.
  # mar_bottom_full is derived from these same numbers instead of guessed,
  # so it always has enough room regardless of scheme.
  #
  # Only the bottom (H) panel gets the full name/detail block; snr and EF
  # just get a small gap (mar_small) since they have no per-panel content of
  # their own anymore (no significance-letter row as of the 2026-09-29
  # removal -- see header).
  mar_small         <- 1.5    # bottom margin for the snr/EF panels -- just a small gap, no per-panel content
  name_first_line   <- 1.8    # margin line where the shared name block starts, under the H panel
  name_line_h       <- 1.5    # margin-lines per wrapped row at name's cex -- empirically tuned by rendering (scaled up with the larger cex below)
  detail_line_h     <- 1.25   # margin-lines per wrapped row at detail's cex
  detail_first_line <- name_first_line + max(name_n_lines) * name_line_h + 0.6
  mar_bottom_full   <- detail_first_line + max(detail_n_lines) * detail_line_h + 1.4   # bottom margin for the H panel (shared name/detail)

  # -----------------------------------------------------------------------
  # 2. Read diff_*.nc layers (one decade, both week types) into one long
  #    table per week type.
  # -----------------------------------------------------------------------
  cat("Reading diff_*.nc layers for decade", decade, "...\n")
  long_tables <- list()
  for (wt in c("onset", "persistence")) {
    snr_wm2 <- read_diff(diff_files$snr[[wt]], decade) / SEC_PER_DAY
    H_raw   <- read_diff(diff_files$H[[wt]],   decade)
    EF_raw  <- read_diff(diff_files$EF[[wt]],  decade)
    # EF change is bounded at +/-1 by construction (difference of two [0,1]
    # evaporative-fraction values) -- a handful of cells exceed that on
    # either side (2 globally >1, both in persistence week, e.g. 6.7; 1
    # globally <-1, in onset week, e.g. -1.22 for dryness ">2") -- a data
    # artifact rather than a real signal. These few cells were also the ones
    # dragging vioplot's internal KDE evaluation domain out far wider than
    # the visible axis (which only ever shows +/-0.2), starving the estimate
    # to a handful of its 100 grid points inside the visible window and
    # producing a distorted, disconnected shape (dryness ">2", both onset
    # and persistence, 2026-09-17 user report -- the >1 half fixed first,
    # then the symmetric <-1 case once >1 alone left onset's own outlier
    # (-1.22) untouched). Dropping both tails here, not just clipping the
    # drawn extent, so every downstream stat (median, IQR, axis limits) in
    # this script also ignores them, not only the violin shape.
    EF_raw[EF_raw > 1 | EF_raw < -1] <- NA
    dt <- rbind(
      data.frame(group = group_vec, weight = cell_weight, variable = "snr", value = snr_wm2),
      data.frame(group = group_vec, weight = cell_weight, variable = "EF",  value = EF_raw),
      data.frame(group = group_vec, weight = cell_weight, variable = "H",   value = H_raw)
    )
    dt <- dt[!is.na(dt$value) & !is.na(dt$group), ]
    dt$group_label <- factor(group_label_lookup[as.character(dt$group)], levels = group_levels_lab)
    cat(" ", wt, "- rows:", nrow(dt), "\n")
    long_tables[[wt]] <- dt
  }

  # -----------------------------------------------------------------------
  # 3. Axis window -- pooled across week-types.
  # -----------------------------------------------------------------------
  pooled <- rbind(long_tables$onset, long_tables$persistence)
  robust_abs_bound <- function(value, weight) max(abs(weighted_quantile(value, weight, c(0.01, 0.99))))
  axis_limits <- setNames(sapply(var_order, function(v) robust_abs_bound(pooled$value[pooled$variable == v], pooled$weight[pooled$variable == v])), var_order)
  cat(sprintf("Per-variable axis limits (+/-): %s\n", paste(sprintf("%s=%.3g", names(axis_limits), axis_limits), collapse = ", ")))

  # -----------------------------------------------------------------------
  # 4. ONE combined PNG: snr (top) / EF (middle) / H (bottom) panels; shared
  #    x-axis (group name/detail) under the bottom panel only -- see header.
  # -----------------------------------------------------------------------
  out_dir_ok <- dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  out_file <- file.path(out_dir, out_filename_fn())
  cat("\nSaving combined plot to:", out_file, "\n")

  # Row sizing in real inches (not bare relative weights) so each panel's
  # margin gets EXACTLY the room its own content needs regardless of scheme
  # -- same reasoning as mar_bottom_full above. line_in is the same
  # empirical inches-per-margin-line calibration used there. No colorbar
  # column anymore (see "NO FILL COLOR / NO COLORBAR" in the header) --
  # just one region per panel now, sized to fig_width.
  line_in     <- 0.167
  plot_area_h <- 5.2   # inches of actual violin plot area, same for every panel
  top_h <- c(3.5, 1.5, 1.5) * line_in         # snr's top margin fits the shared subtitle; EF/H just a small gap
  bot_h <- c(mar_small, mar_small, mar_bottom_full) * line_in
  row_h <- top_h + plot_area_h + bot_h
  fig_height <- sum(row_h)

  png(out_file, width = fig_width, height = fig_height, units = "in", res = 300, bg = "white")
  on.exit(dev.off(), add = TRUE)
  layout(matrix(c(1, 2, 3), nrow = 3), heights = row_h)

  side_spec <- list(onset = list(side = "left", sign = -1), persistence = list(side = "right", sign = 1))

  for (vi in seq_along(var_order)) {
    variable_key <- var_order[vi]
    cat(sprintf("\n=== %s ===\n", variable_key))
    is_ef     <- variable_key == "EF"
    is_top    <- vi == 1
    is_bottom <- vi == length(var_order)
    mar_top_this    <- if (is_top) 3.5 else 1.5
    mar_bottom_this <- if (is_bottom) mar_bottom_full else mar_small
    ylim  <- if (is_ef) c(-0.2, 0.2) else c(-1, 1) * axis_limits[variable_key] * 1.15

    par(mar = c(mar_bottom_this, 7, mar_top_this, 2), xpd = FALSE)
    plot(NA, xlim = c(0.3, n_groups + 0.7), ylim = ylim, xaxt = "n", yaxt = "n",
         xlab = "", ylab = "", main = NULL, bty = "n")
    abline(h = pretty(ylim), col = "gray90")
    abline(h = 0, col = "gray40", lwd = 1.3)

    stats_list <- vector("list", n_groups)
    for (gi in seq_along(group_order)) {
      x0 <- gi
      stats_list[[gi]] <- list()
      for (wt in c("onset", "persistence")) {
        dv <- long_tables[[wt]]
        d <- dv[dv$variable == variable_key & dv$group_label == group_levels_lab[gi] & is.finite(dv$value) & is.finite(dv$weight) & dv$weight > 0, ]
        spec <- side_spec[[wt]]
        if (nrow(d) < 2) {
          text(x0 + spec$sign * 0.28, mean(ylim), "no data", font = 3, col = "gray50", cex = 1.2)
          next
        }
        q <- weighted_quantile(d$value, d$weight, c(0.25, 0.5, 0.75))
        stats_list[[gi]][[wt]] <- list(q1 = q[1], med = q[2], q3 = q[3])
        # Violin SHAPE is the raw, unweighted per-cell values (d$value)
        # directly -- see AREA-WEIGHTING SCOPE in the header. No resampling
        # needed now that the shape doesn't need to fake area-weighting.
        # h (bandwidth) -- vioplot's own automatic choice (via sm::sm.density's
        # normal-reference rule) is WAY too wide for a sharply-peaked,
        # long-tailed distribution like dryness ">2"'s EF (the whole reason
        # the ridgeline needed to isolate it): confirmed directly, h=0.175
        # from sm.density's own rule vs. h=0.0018 from stats::density()'s
        # default (bw.nrd0) on the SAME data -- ~100x wider, enough to
        # smooth the true sharp spike into a bland, generic-looking diamond
        # indistinguishable from every other class (confirmed by first
        # rendering with sm.density's default and finding exactly that: >2
        # rendered with no visible difference from the other 3 classes,
        # unlike every other version of this analysis). Passing bw.nrd0()'s
        # bandwidth explicitly -- the same rule stats::density() uses, and
        # so the same one compute_weighted_density_df() implicitly uses for
        # every ggplot2 ridgeline/violin in this project -- keeps this
        # figure's smoothing comparable to those, instead of trusting
        # sm.density's own unrelated default.
        # range=1000: vioplot's default (1.5) draws the violin body only out
        # to q1/q3 +/- range*IQR (clamped to data min/max) -- for the same
        # tight-IQR groups this would ALSO truncate the long tail before the
        # bandwidth fix even gets a chance to show it. A large range forces
        # the true data min/max to be what determines the drawn extent.
        # drawRect=FALSE: our own median/IQR marks are drawn afterward,
        # offset per side -- see header.
        vioplot(d$value, at = x0, side = spec$side, add = TRUE, col = "gray85",
                border = "black", lwd = 0.8, drawRect = FALSE, range = 1000,
                h = bw.nrd0(d$value))
      }
    }

    # Median/IQR marks -- AFTER every violin, so neither side's polygon can
    # paint over the other's marks (see header).
    for (gi in seq_along(group_order)) {
      x0 <- gi
      for (wt in c("onset", "persistence")) {
        st <- stats_list[[gi]][[wt]]
        if (is.null(st)) next
        xm <- x0 + side_spec[[wt]]$sign * mark_offset
        segments(xm, st$q1, xm, st$q3, lwd = 2.4, col = "black")
        points(xm, st$med, pch = 21, bg = "white", col = "black", cex = 1.7, lwd = 1.3)
      }
    }

    axis(2, las = 1, cex.axis = 1.75)
    mtext(var_titles[[variable_key]], side = 2, line = 4.8, cex = 1.6)
    if (is_top) {
      mtext("Left = onset  ·  Right = persistence",
            side = 3, line = 0.5, cex = 1.0, font = 3)
    }

    # Shared x-axis label block (group name + detail), drawn ONCE, under the
    # bottom (H) panel only -- same groups/order in every panel, so
    # repeating this per panel would be redundant. One mtext() call PER
    # WRAPPED ROW (never an embedded "\n" in one call) -- see
    # wrapped_name/wrapped_detail's header comment for why: mtext()'s
    # `line=` anchors the LAST row of a "\n"-joined string, not the first.
    if (is_bottom) {
      for (gi in seq_len(n_groups)) {
        nm <- wrapped_name[[gi]]
        for (r in seq_along(nm)) mtext(nm[r], side = 1, at = gi, line = name_first_line + (r - 1) * name_line_h, cex = 1.35, font = 2, col = "black")
        dt <- wrapped_detail[[gi]]
        for (r in seq_along(dt)) mtext(dt[r], side = 1, at = gi, line = detail_first_line + (r - 1) * detail_line_h, cex = 1.1, col = "gray45")
      }
    }
  }

  cat("\n=== Script completed successfully ===\n")
  invisible(list(group_levels = group_levels_lab, axis_limits = axis_limits, out_path = out_file))
}
