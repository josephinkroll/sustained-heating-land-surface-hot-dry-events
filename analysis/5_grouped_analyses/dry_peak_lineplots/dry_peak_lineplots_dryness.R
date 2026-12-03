# paths: analysis/paths.env (run from the repository root, or set CDH_ROOT)
source(file.path(Sys.getenv("CDH_ROOT", "."), "analysis", "cdh_config.R"))
source(file.path(cdh$code_dir, "5_grouped_analyses/dry_peak_lineplots/dry_peak_lineplots_core.R"))

# =============================================================================
# Per-dryness-class dry-peak percentile-trajectory line graphs (one PNG per
# class). Thin driver around dry_peak_lineplots_core.R.
# =============================================================================

provider <- get_group_provider("dryness")

# provider$labels equals provider$levels verbatim for this scheme (the class
# code IS its own display label), so the file_stem_fn default would just be
# safe_name(code) -- fine, but "<0.7"/">2" gsub into odd leading-underscore
# stems ("_0_7", "_2"). A small explicit map reads better on disk.
dryness_file_stems <- c("<0.7" = "lt0.7", "0.7-1.2" = "0.7to1.2", "1.2-2" = "1.2to2", ">2" = "gt2")

result <- run_dry_peak_lineplots(
  provider          = provider,
  n_lag             = 50,
  use_decades       = c("10"),
  use_area_weighting      = TRUE,
  use_event_duration_mask = TRUE,
  plot_lag_max      = 7,
  group_axis_label  = "long-term dryness class",
  panel_title_fn    = function(code) sprintf("Long-term dryness %s", code),
  file_stem_fn      = function(code) paste0("dryness_", dryness_file_stems[[code]])
)
