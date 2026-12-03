# paths: analysis/paths.env (run from the repository root, or set CDH_ROOT)
source(file.path(Sys.getenv("CDH_ROOT", "."), "analysis", "cdh_config.R"))
source(file.path(cdh$code_dir, "5_grouped_analyses/diff_var_distributions/violin_split_diff_vars_core.R"))

# =============================================================================
# Per-dryness-class SPLIT-VIOLIN charts of week-to-week diff-variable CHANGE,
# 2010s only -- onset (left half) vs. persistence (right half) of each violin
# (2026-09-16, user request; figure layout: see violin_split_diff_vars_core.R).
#
# group_order left at the core's default (NULL -> provider$levels), the
# ordinal dryness order (<0.7, 0.7-1.2, 1.2-2, >2, driest last), like the
# other dryness drivers.
#
# X-AXIS LABELS (2026-09-17 revision, user request): display names swapped
# from the raw numeric class codes ("<0.7" etc.) to descriptive names
# (Humid/Transitional/Semi-arid/Arid). Scoped to THIS driver only -- overrides
# a local copy of provider$labels rather than editing get_dryness_provider()
# in grouping_schemes.R, so every other dryness-scheme script (ridgeline,
# boxplot, dry_peak_lineplots, weeks_prior_peak_barplot) keeps showing the
# numeric codes unless asked otherwise. provider$levels (the underlying
# class CODES used for ordering/matching/detail-stat lookups) is untouched --
# only the DISPLAY text changes.
# =============================================================================

provider <- get_group_provider("dryness")
provider$labels <- setNames(
  c("Humid", "Transitional", "Semi-arid", "Arid"),
  provider$levels
)

result <- run_violin_split_diff_vars(
  provider = provider,
  decade   = "10"
)
