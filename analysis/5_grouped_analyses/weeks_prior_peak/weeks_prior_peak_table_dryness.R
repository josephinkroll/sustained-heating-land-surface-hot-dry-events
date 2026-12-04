# paths: analysis/paths.env (run from the repository root, or set CDH_ROOT)
source(file.path(Sys.getenv("CDH_ROOT", "."), "analysis", "cdh_config.R"))
library(terra)
library(data.table)
library(openxlsx)

source(file.path(cdh$code_dir, "5_grouped_analyses/shared/grouping_schemes.R"))

# =============================================================================
# weeks_prior_peak_table_dryness.R -- Excel table of area-weighted median
# week-to-week change in H / snr / EF, for the 10 weeks before the dryness
# peak through the peak week itself (offsets -10..0), stratified by
# long-term dryness class and heat phase (onset / persistence). Offset range
# deliberately matches weeks_prior_peak_barplot_*.R's offset_max = 0, so the
# table's rightmost column lines up with the plot's x = 0.
#
# Reuses the same per-occurrence data pipeline as
# weeks_prior_peak_barplot_core.R (sections 1-7: same raw cache, same
# offset_diffs_<var>.rds per-occurrence diffs, same area-weighted median,
# same min_cells=50 reliability threshold) but skips the duration-survival
# bar-height math and the plot itself -- this script's only output is the
# table below, not a figure. See weeks_prior_peak_barplot_core.R's header
# comment for why per-occurrence (not per-cell) medians are used.
#
# Layout: one row per (dryness class x heat phase x variable) -- 4 classes x
# 2 phases x 3 variables = 24 rows -- one column per week before peak
# (10 -> 0, left to right = further from peak -> the peak week), plus a
# trailing linear-slope column fit across the same displayed weeks.
# =============================================================================

CACHE_VERSION    <- "v2_scheme_agnostic"
raw_cache_path   <- file.path(cdh$rdata_dir, "weeks_prior_peak_raw.rds")
offset_diffs_dir <- cdh$rdata_dir
out_path         <- file.path(cdh$fig_dir, "weeks_prior_peak_median_change_by_dryness.xlsx")

min_cells   <- 50        # reliability cutoff, matches weeks_prior_peak_barplot_core.R default
offsets_out <- -10:0     # "10 weeks prior to peak" through the peak week -- matches the plot's x-axis
variables   <- c("H", "snr", "EF")

weighted_median <- function(value, weight) {
  keep <- !is.na(value) & !is.na(weight)
  value <- value[keep]; weight <- weight[keep]
  if (length(value) == 0L) return(NA_real_)
  ord <- order(value)
  value <- value[ord]; weight <- weight[ord]
  value[which(cumsum(weight) >= sum(weight) / 2)[1]]
}

# OLS slope of y on x (closed-form, equivalent to coef(lm(y ~ x))[2]) --
# used to fit a trend line through each row's already-aggregated weekly
# median values, dropping any NA (unreliable) weeks; NA if fewer than 2
# usable points or x has zero variance.
lm_slope <- function(x, y) {
  keep <- !is.na(x) & !is.na(y)
  x <- x[keep]; y <- y[keep]
  if (length(x) < 2 || var(x) == 0) return(NA_real_)
  sum((x - mean(x)) * (y - mean(y))) / sum((x - mean(x))^2)
}

# -----------------------------------------------------------------------
# 1. Raw cache (same cache weeks_prior_peak_barplot_core.R sections 1-4
#    build) -- must already exist (any weeks_prior_peak_barplot_*.R driver
#    builds it on its first run, a long job); this script does NOT rebuild it,
#    it just stops with a clear message if it's missing or stale.
# -----------------------------------------------------------------------
stopifnot("raw cache missing -- run any weeks_prior_peak_barplot_*.R driver once first to build it" =
            file.exists(raw_cache_path))
raw_cache <- readRDS(raw_cache_path)
stopifnot("raw cache is stale (cache_version mismatch) -- rerun a weeks_prior_peak_barplot_*.R driver to rebuild it" =
            identical(raw_cache$cache_version, CACHE_VERSION))

heat_dt <- raw_cache$heat_dt
setDT(heat_dt)

provider   <- get_group_provider("dryness")
cell_group <- provider$cell_group
heat_dt[, group := cell_group[cell_id]]
heat_dt <- heat_dt[!is.na(group)]
heat_dt <- heat_dt[offset %in% offsets_out]

# -----------------------------------------------------------------------
# 2. Per-variable area-weighted median change, by group x offset x
#    category -- same merge/aggregate logic as weeks_prior_peak_barplot_
#    core.R sections 6-7, just for three variables instead of one, and
#    without the dry_only/duration-survival bar-height math (not needed
#    for this table).
# -----------------------------------------------------------------------
summary_list <- lapply(variables, function(v) {
  offset_diffs <- readRDS(file.path(offset_diffs_dir, sprintf("offset_diffs_%s.rds", v)))
  dt <- merge(heat_dt,
              offset_diffs[, .(cell_id, event_idx, category, offset, var_value = diff_value)],
              by = c("cell_id", "event_idx", "category", "offset"), all.x = TRUE)

  # snr diffs are in J/m^2/day (ERA5 accumulated net radiation); divide by
  # 86400 s -> W/m^2, same conversion as weeks_prior_peak_barplot_core.R,
  # so Delta-snr sits on the same footing as Delta-H.
  if (v == "snr") dt[, var_value := var_value / 86400]

  full_grid <- CJ(group = provider$levels, offset = offsets_out, category = c("onset", "persistence"))
  s <- dt[, .(n_cells = uniqueN(cell_id), var_change = weighted_median(var_value, area)),
          by = .(group, offset, category)]
  s <- merge(full_grid, s, by = c("group", "offset", "category"), all.x = TRUE)
  s[is.na(n_cells), n_cells := 0L]
  s[n_cells < min_cells, var_change := NA_real_]
  s[, variable := v]
  s
})
summary_dt <- rbindlist(summary_list)

n_unreliable <- summary_dt[, sum(is.na(var_change))]
if (n_unreliable > 0L)
  message(sprintf("%d / %d (group x offset x category x variable) cell(s) have < %d contributing grid cells -> left blank / dropped from the slope fit",
                  n_unreliable, nrow(summary_dt), min_cells))

# Linear slope per (group, category, variable), fit across the same
# displayed weeks (offsets -10..0) on the already-aggregated weekly medians.
slope_dt <- summary_dt[, .(slope = lm_slope(offset, var_change)), by = .(group, category, variable)]

# -----------------------------------------------------------------------
# 3. Reshape to the requested layout.
# -----------------------------------------------------------------------
wide <- dcast(summary_dt, group + category + variable ~ offset, value.var = "var_change")
setnames(wide, as.character(offsets_out), paste0("week_", abs(offsets_out)))
wide <- merge(wide, slope_dt, by = c("group", "category", "variable"))
wide <- wide[, c("group", "category", "variable", paste0("week_", 10:0), "slope"), with = FALSE]

var_label <- c(H = "ΔH (W/m²)", snr = "Δsnr (W/m²)", EF = "ΔEF (unitless)")
class_label <- c("<0.7" = "<0.7 (humid)", "0.7-1.2" = "0.7-1.2 (transitional)",
                  "1.2-2" = "1.2-2 (semi-arid)", ">2" = ">2 (arid)")
phase_label <- c(onset = "Onset", persistence = "Persistence")

wide[, group    := factor(group, levels = provider$levels)]
wide[, category := factor(category, levels = c("onset", "persistence"))]
wide[, variable := factor(variable, levels = variables)]
setorder(wide, group, category, variable)

wide[, group    := class_label[as.character(group)]]
wide[, category := phase_label[as.character(category)]]
wide[, variable := var_label[as.character(variable)]]
setnames(wide, c("group", "category", "variable", "slope"),
         c("Long-term dryness class", "Heat phase", "Variable", "Slope (per week)"))

# -----------------------------------------------------------------------
# 4. Write to Excel: blocked/merged row labels (dryness class spans its 6
#    rows, phase spans its 3), bold header with a merged "weeks before
#    peak" super-header, light border between dryness-class blocks.
# -----------------------------------------------------------------------
wb <- createWorkbook()
addWorksheet(wb, "Median change by dryness")

n_label_cols   <- 3L
n_week_cols    <- 11L
n_slope_cols   <- 1L
n_total_cols   <- n_label_cols + n_week_cols + n_slope_cols
slope_col      <- n_label_cols + n_week_cols + 1L
header_row     <- 1L
subheader_row  <- 2L
data_start_row <- 3L
n_data_rows    <- nrow(wide)

writeData(wb, 1, "Weeks before dryness peak", startRow = header_row, startCol = n_label_cols + 1)
mergeCells(wb, 1, cols = (n_label_cols + 1):(n_label_cols + n_week_cols), rows = header_row)

header_labels <- c(names(wide)[1:n_label_cols], as.character(10:0), names(wide)[slope_col])
writeData(wb, 1, as.data.frame(t(header_labels), stringsAsFactors = FALSE),
          startRow = subheader_row, startCol = 1, colNames = FALSE)
writeData(wb, 1, wide, startRow = data_start_row, startCol = 1, colNames = FALSE)

header_style <- createStyle(textDecoration = "bold", halign = "center", valign = "center",
                             border = "TopBottom", borderStyle = "medium")
addStyle(wb, 1, header_style, rows = header_row, cols = (n_label_cols + 1):(n_label_cols + n_week_cols))
addStyle(wb, 1, header_style, rows = subheader_row, cols = 1:n_total_cols)
addStyle(wb, 1, createStyle(textDecoration = "bold", halign = "center", valign = "center", wrapText = TRUE),
         rows = subheader_row, cols = slope_col, stack = TRUE)

label_style <- createStyle(valign = "center", wrapText = TRUE)
addStyle(wb, 1, label_style, rows = data_start_row:(data_start_row + n_data_rows - 1),
         cols = 1:n_label_cols, gridExpand = TRUE)

# EF is ~2 orders of magnitude smaller than H/snr (unitless fraction vs.
# W/m^2) -- needs its own (finer) number format or "0.00" rounds every
# value to +/-0.00; the slope column (a per-week rate) is finer again than
# the raw weekly values, for both unit families. variable cycles fastest
# in the sort (group, category, variable), so EF is every 3rd data row.
data_rows  <- data_start_row:(data_start_row + n_data_rows - 1)
ef_rows    <- data_rows[seq(length(variables), n_data_rows, by = length(variables))]
hsnr_rows  <- setdiff(data_rows, ef_rows)
week_cols  <- (n_label_cols + 1):(n_label_cols + n_week_cols)

addStyle(wb, 1, createStyle(numFmt = "0.00"), rows = hsnr_rows, cols = week_cols, gridExpand = TRUE)
addStyle(wb, 1, createStyle(numFmt = "0.0000"), rows = ef_rows, cols = week_cols, gridExpand = TRUE)
addStyle(wb, 1, createStyle(numFmt = "0.000"), rows = hsnr_rows, cols = slope_col, gridExpand = TRUE)
addStyle(wb, 1, createStyle(numFmt = "0.00000"), rows = ef_rows, cols = slope_col, gridExpand = TRUE)

# Merge "Long-term dryness class" over each class's 6 rows, "Heat phase"
# over each phase's 3 rows, and draw a medium top border between classes.
rows_per_class <- 2L * length(variables)   # 2 phases x 3 variables = 6
rows_per_phase <- length(variables)        # 3
for (i in seq_along(provider$levels)) {
  r0 <- data_start_row + (i - 1) * rows_per_class
  r1 <- r0 + rows_per_class - 1
  mergeCells(wb, 1, cols = 1, rows = r0:r1)
  addStyle(wb, 1, createStyle(valign = "center", wrapText = TRUE, border = "Top", borderStyle = "medium"),
           rows = r0, cols = 1:n_total_cols, stack = TRUE)
  for (p in 0:1) {
    pr0 <- r0 + p * rows_per_phase
    pr1 <- pr0 + rows_per_phase - 1
    mergeCells(wb, 1, cols = 2, rows = pr0:pr1)
  }
}

freezePane(wb, 1, firstActiveRow = data_start_row, firstActiveCol = n_label_cols + 1)
setColWidths(wb, 1, cols = 1, widths = 20)
setColWidths(wb, 1, cols = 2, widths = 12)
setColWidths(wb, 1, cols = 3, widths = 16)
setColWidths(wb, 1, cols = week_cols, widths = 9)
setColWidths(wb, 1, cols = slope_col, widths = 14)

note_row <- data_start_row + n_data_rows + 1
writeData(wb, 1, paste0(
  "Area-weighted median week-to-week change per grid cell, computed once per (cell x dry event x heat week) occurrence. ",
  "Columns count down to the dryness peak (\"10\" = 10 weeks before peak, ..., \"0\" = the peak week itself -- ",
  "same offset range as weeks_prior_peak_barplot_*.R's x-axis). ",
  "Slope = linear trend (per week) fit through that same row's 11 weekly medians (columns \"10\" through \"0\"). ",
  "Blank = fewer than ", min_cells, " contributing grid cells at that combination (unreliable; also dropped from the slope fit). ",
  "2010-2019 (decade \"10\")."
), startRow = note_row, startCol = 1)
addStyle(wb, 1, createStyle(textDecoration = "italic", fontSize = 9), rows = note_row, cols = 1)

saveWorkbook(wb, out_path, overwrite = TRUE)

cat("Script completed successfully!\n")
if (n_unreliable > 0L) cat(sprintf("%d cell(s) blanked out for reliability (n_cells < %d)\n", n_unreliable, min_cells))
cat(sprintf("Output saved to: %s\n", out_path))

invisible(list(summary_dt = summary_dt, wide = wide, out_path = out_path))
