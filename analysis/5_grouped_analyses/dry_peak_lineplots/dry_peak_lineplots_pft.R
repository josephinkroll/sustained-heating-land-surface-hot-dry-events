# paths: analysis/paths.env (run from the repository root, or set CDH_ROOT)
source(file.path(Sys.getenv("CDH_ROOT", "."), "analysis", "cdh_config.R"))
source(file.path(cdh$code_dir, "5_grouped_analyses/dry_peak_lineplots/dry_peak_lineplots_core.R"))

# =============================================================================
# Per-PFT dry-peak percentile-trajectory line graphs (one PNG per class).
# Thin driver around dry_peak_lineplots_core.R, like dry_peak_lineplots_dryness.R.
#
# This core has no shared-scale or isolation concerns to tune (fixed 0-100
# percentile y-axis for every group, one standalone PNG per group, reuses
# the shared dry_peak_raw_events_<var>_<run_tag>.rds cache that the dryness
# driver also uses) -- nothing scheme-specific needed beyond the
# text label. Default file_stem_fn/panel_title_fn both work fine as-is for
# PFT (labels equal levels, so no dryness-style "<0.7"-style symbol cleanup
# is needed), but panel_title_fn is set explicitly anyway to avoid the
# generic default's slightly redundant "PFT class: <name>" phrasing.
# =============================================================================

provider <- get_group_provider("pft")

result <- run_dry_peak_lineplots(
  provider                = provider,
  n_lag                   = 50,
  use_decades             = c("10"),
  use_area_weighting      = TRUE,
  use_event_duration_mask = TRUE,
  plot_lag_max            = 7,
  group_axis_label        = "PFT class",
  panel_title_fn          = function(code) sprintf("PFT: %s", code)
)
