# paths: analysis/paths.env (run from the repository root, or set CDH_ROOT)
source(file.path(Sys.getenv("CDH_ROOT", "."), "analysis", "cdh_config.R"))
source(file.path(cdh$code_dir, "5_grouped_analyses/diff_var_distributions/ridgeline_diff_vars_core.R"))

# =============================================================================
# Per-PFT ridgeline charts of week-to-week diff-variable CHANGE, all 4
# decades overlaid as unfilled outline curves (by-decade mode). Thin driver
# around ridgeline_diff_vars_core.R.
#
# isolate_levels left at the PFT provider's own default (empty).
# =============================================================================

provider <- get_group_provider("pft")

result <- run_ridgeline_diff_vars(
  provider         = provider,
  decades          = c("80", "90", "00", "10"),
  group_axis_label = "PFT class"
)
