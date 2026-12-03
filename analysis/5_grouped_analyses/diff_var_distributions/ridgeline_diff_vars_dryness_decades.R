# paths: analysis/paths.env (run from the repository root, or set CDH_ROOT)
source(file.path(Sys.getenv("CDH_ROOT", "."), "analysis", "cdh_config.R"))
source(file.path(cdh$code_dir, "5_grouped_analyses/diff_var_distributions/ridgeline_diff_vars_core.R"))

# =============================================================================
# Per-dryness-class ridgeline charts of week-to-week diff-variable CHANGE,
# all 4 decades overlaid as unfilled outline curves (by-decade mode). Thin
# driver around ridgeline_diff_vars_core.R, plus an isolation override: ">2"
# gets its own height scale/row because of its EF spike, confirmed
# numerically (>2's EF density peaks 3-20x taller than the other 3 classes
# in every decade/week-type) and visually before applying this. Set here
# per-call (user's choice, 2026-09-14), not in grouping_schemes.R's dryness
# provider itself.
#
# ROW ORDER (2026-09-15, user request): rows sorted by long-term dryness
# class itself (provider$levels' ordinal order, driest last: <0.7, 0.7-1.2,
# 1.2-2, >2) instead of the core's default H-peak-location ordering, mirroring
# the 2010s driver's change so the two modes don't drift apart. >2 stays
# pinned to its own isolated row regardless.
#
# 2026-09-18 layout revamp (user request): combined into one PNG per
# week_type (snr | EF | H columns, sharing one row-label column and one
# decade legend) instead of 6 standalone files; bigger text; row names
# renamed to descriptive dryness classes (display-only -- provider$levels,
# the actual codes used for joins/filters, is untouched); detail text (n /
# %-dry-area) faded via alpha and now wraps to 2 lines (core-level wording
# fix, also clarifies what the fixed-cell-set restriction means); title
# removed.
# =============================================================================

provider <- get_group_provider("dryness")

provider$labels <- c(
  "<0.7"    = "Humid",
  "0.7-1.2" = "Transitional",
  "1.2-2"   = "Semi-arid",
  ">2"      = "Arid"
)

result <- run_ridgeline_diff_vars(
  provider            = provider,
  decades             = c("80", "90", "00", "10"),
  isolate_levels      = ">2",
  group_order         = provider$levels,
  group_axis_label    = "long-term dryness class",
  combine_variables    = TRUE,
  show_title           = FALSE,
  text_scale           = 1.4,
  detail_alpha         = 0.75,
  detail_color         = "gray30",
  detail_text_size     = 5.9,
  axis_text_size       = 19,
  legend_text_size     = 19,
  legend_text_margin_r = 22,
  label_margin_left    = 850,
  combined_rel_widths  = c(2.6, 1, 1),
  combined_fig_width   = 36
)
