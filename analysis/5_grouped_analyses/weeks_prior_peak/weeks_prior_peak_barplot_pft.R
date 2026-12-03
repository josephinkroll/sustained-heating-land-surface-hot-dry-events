# paths: analysis/paths.env (run from the repository root, or set CDH_ROOT)
source(file.path(Sys.getenv("CDH_ROOT", "."), "analysis", "cdh_config.R"))
source(file.path(cdh$code_dir, "5_grouped_analyses/weeks_prior_peak/weeks_prior_peak_barplot_core.R"))

# =============================================================================
# Weeks-before-peak composite, grouped by PFT class.
#
# Layout: per-row own y-axis, largest-affected-area-first, NOT dryness's
# shared-axis/ordinal one -- PFT's 8 classes vary in size from Crops (~29% of
# dry-affected land) down to Needleleaf Deciduous Forest (~0%: 0-1 valid
# cells out of 11,293 classified, every decade, every variable), a much
# larger spread than dryness's comparatively even 4 classes, so one shared
# scale would flatten the smaller classes.
#
# No isolate_levels override needed here (unlike the ridgeline core, this
# one has no shared-height-scale mechanism to blow out in the first place --
# each row auto-scales to its own panels' data via shared_y_axis = FALSE).
# =============================================================================

plot_variable <- "EF"   # "EF", "H" or "snr" -- selects offset_diffs_<var>.rds

provider <- get_group_provider("pft")

order_by_area_desc <- function(dur_dt) {
  sz <- dur_dt[, .(max_area = max(area_drys)), by = group]
  setorder(sz, -max_area)
  as.character(sz$group)
}

result <- run_weeks_prior_peak_barplot(
  provider         = provider,
  plot_variable    = plot_variable,
  decade           = "10",
  groups_per_row   = 4,
  shared_y_axis    = FALSE,
  group_order      = order_by_area_desc,
  class_col_name   = "pft_class",
  group_axis_label = "PFT class"
)
