# paths: analysis/paths.env (run from the repository root, or set CDH_ROOT)
source(file.path(Sys.getenv("CDH_ROOT", "."), "analysis", "cdh_config.R"))
source(file.path(cdh$code_dir, "5_grouped_analyses/weeks_prior_peak/weeks_prior_peak_barplot_core.R"))

# =============================================================================
# Weeks-before-peak composite, grouped by long-term dryness class.
# Thin driver around weeks_prior_peak_barplot_core.R.
#
# Layout: all 4 classes share ONE y-axis (shared_y_axis = TRUE) since they're
# comparable in cardinality and the point is a direct visual comparison
# across classes; panels stay in ordinal class order (group_order left at its
# default = provider$levels), NOT sorted by area affected.
#
# Output: weeks_prior_peak_barplot_dryness_<var>.png (the scheme is part of
# the name, so the file says which grouping produced it); the CSV name also
# contains "by_dryness".
# =============================================================================

plot_variable <- "snr"   # "EF", "H" or "snr" -- selects offset_diffs_<var>.rds

provider <- get_group_provider("dryness")

result <- run_weeks_prior_peak_barplot(
  provider         = provider,
  plot_variable    = plot_variable,
  decade           = "10",
  groups_per_row   = 2,
  shared_y_axis    = TRUE,
  class_col_name   = "dryness_class",
  region_label_map = c("<0.7" = "humid", "0.7-1.2" = "sub-humid", "1.2-2" = "semi-arid", ">2" = "arid"),
  panel_labels     = setNames(paste0("Long-term dryness ", provider$levels), provider$levels),
  group_axis_label = "long-term dryness class"
)
