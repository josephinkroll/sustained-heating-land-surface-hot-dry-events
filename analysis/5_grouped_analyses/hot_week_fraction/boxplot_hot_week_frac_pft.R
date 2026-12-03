# paths: analysis/paths.env (run from the repository root, or set CDH_ROOT)
source(file.path(Sys.getenv("CDH_ROOT", "."), "analysis", "cdh_config.R"))
source(file.path(cdh$code_dir, "5_grouped_analyses/hot_week_fraction/boxplot_hot_week_frac_core.R"))

# =============================================================================
# Hot-week-fraction boxplots by PFT class and decade. Thin driver around
# boxplot_hot_week_frac_core.R (grid layout sized for 8 groups).
# =============================================================================

provider <- get_group_provider("pft")

result <- run_boxplot_hot_week_frac(
  provider         = provider,
  n_cols           = 4,   # 8 classes -> 2x4 grid
  group_axis_label = "PFT Class"
)
