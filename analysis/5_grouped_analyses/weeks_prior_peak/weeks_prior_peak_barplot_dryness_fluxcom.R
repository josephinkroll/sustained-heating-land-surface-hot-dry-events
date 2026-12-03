# paths: analysis/paths.env (run from the repository root, or set CDH_ROOT)
source(file.path(Sys.getenv("CDH_ROOT", "."), "analysis", "cdh_config.R"))
source(file.path(cdh$code_dir, "5_grouped_analyses/weeks_prior_peak/weeks_prior_peak_barplot_core.R"))

# =============================================================================
# Weeks-before-peak composite, grouped by long-term dryness class --
# independent-data variant: dry events + hot weeks from SoMo.ml soil moisture
# (fluxcom_SoMo_events.R) instead of ERA5-Land, colour = FLUXCOM Delta-H
# instead of GLEAM. Same core and layout as weeks_prior_peak_barplot_dryness.R;
# only the inputs differ. Run fluxcom_offset_diffs.R first.
#
# The three path arguments marked below are REQUIRED, not cosmetic:
#   raw_cache_path -- the core's default cache weeks_prior_peak_raw.rds holds
#                     the ERA5-Land events and carries the same cache_version
#                     tag, so without this the core would silently reuse it
#                     (ERA5-Land bar heights, SoMo-matched colours -> mostly NA).
#   peaks_path / hot_weeks_path -- the SoMo event set the FLUXCOM diffs were
#                     sampled at; also feeds the "% dry-affected land · n cells"
#                     panel labels.
#   out_path_csv   -- the default would overwrite the ERA5-Land
#                     weeks_prior_peak_area_pct_by_dryness.csv.
#
# Output: Figures/cDH/revisions/weeks_prior_peak_barplot_dryness_H_FluxCom.png
#         Figures/cDH/revisions/weeks_prior_peak_area_pct_by_dryness_SoMo.csv
# =============================================================================

rdata_dir   <- cdh$rdata_dir
fig_dir     <- cdh$fig_dir
somo_events <- file.path(rdata_dir, "somo_events_10.RData")

provider <- get_group_provider("dryness")

result <- run_weeks_prior_peak_barplot(
  provider         = provider,
  plot_variable    = "H_FluxCom",   # selects offset_diffs_H_FluxCom.rds (already W/m2)
  decade           = "10",
  groups_per_row   = 2,
  shared_y_axis    = TRUE,
  class_col_name   = "dryness_class",
  region_label_map = c("<0.7" = "humid", "0.7-1.2" = "sub-humid", "1.2-2" = "semi-arid", ">2" = "arid"),
  panel_labels     = setNames(paste0("Long-term dryness ", provider$levels), provider$levels),
  group_axis_label = "long-term dryness class",
  plot_title       = paste0("Dry-event duration survival and concurrent heat\n",
                            "by weeks before peak (2010-2019)\n",
                            "SoMo.ml dry events — coloured by FLUXCOM ΔH"),
  title_in         = 0.85,   # 3-line title (core default 0.5 fits 2 lines)
  peaks_path       = somo_events,                                            # REQUIRED
  hot_weeks_path   = somo_events,                                            # REQUIRED
  raw_cache_path   = file.path(rdata_dir, "weeks_prior_peak_raw_SoMo.rds"),  # REQUIRED
  out_path_csv     = file.path(fig_dir, "weeks_prior_peak_area_pct_by_dryness_SoMo.csv")  # REQUIRED
)
