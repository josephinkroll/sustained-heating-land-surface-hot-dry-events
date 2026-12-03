# paths: analysis/paths.env (run from the repository root, or set CDH_ROOT)
source(file.path(Sys.getenv("CDH_ROOT", "."), "analysis", "cdh_config.R"))
source(file.path(cdh$code_dir, "5_grouped_analyses/hot_week_fraction/boxplot_hot_week_frac_core.R"))

# =============================================================================
# Hot-week-fraction boxplots by long-term dryness class and decade. Thin
# driver around boxplot_hot_week_frac_core.R (grid layout sized for 4 groups).
#
# 2026-09-17: title/caption removed, text enlarged, boxes narrowed, and
# panels labeled with descriptive dryness-class names instead of the
# provider's numeric Budyko-index codes, on request. Display-only -- doesn't
# touch grouping_schemes.R's dryness provider, so the CSV and every other
# dryness-scheme script still use <0.7/0.7-1.2/1.2-2/>2.
# =============================================================================

provider <- get_group_provider("dryness")

dryness_display_labels <- c(
  "<0.7"    = "Humid",
  "0.7-1.2" = "Transitional",
  "1.2-2"   = "Semi-arid",
  ">2"      = "Arid"
)

result <- run_boxplot_hot_week_frac(
  provider         = provider,
  n_cols           = 2,   # 4 classes -> 2x2 grid
  group_axis_label = "Long-term Dryness Class",
  panel_title_fn   = function(code) dryness_display_labels[[code]],
  show_title       = FALSE,
  show_caption     = FALSE,
  text_scale       = 1.6,
  box_width        = 0.45
)
