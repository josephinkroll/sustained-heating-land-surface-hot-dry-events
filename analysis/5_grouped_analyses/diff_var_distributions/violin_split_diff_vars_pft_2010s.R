# paths: analysis/paths.env (run from the repository root, or set CDH_ROOT)
source(file.path(Sys.getenv("CDH_ROOT", "."), "analysis", "cdh_config.R"))
source(file.path(cdh$code_dir, "5_grouped_analyses/diff_var_distributions/violin_split_diff_vars_core.R"))

# =============================================================================
# Per-PFT-class SPLIT-VIOLIN charts of week-to-week diff-variable CHANGE,
# 2010s only -- onset (left half) vs. persistence (right half) of each violin
# (2026-09-16, user request; figure layout: see violin_split_diff_vars_core.R).
#
# group_order left at the core's default (NULL -> provider$levels), PFT's own
# hand-authored tree/crop/grass/mixed order. Needleleaf Deciduous Forest
# (near-zero valid cells for this diff-variable family) is expected to show "no data"
# on one or both halves rather than a degenerate vioplot call or a silently
# missing column -- confirmed after running, not just assumed.
# =============================================================================

provider <- get_group_provider("pft")

result <- run_violin_split_diff_vars(
  provider = provider,
  decade   = "10"
)
