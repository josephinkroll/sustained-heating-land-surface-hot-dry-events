# paths: analysis/paths.env (run from the repository root, or set CDH_ROOT)
source(file.path(Sys.getenv("CDH_ROOT", "."), "analysis", "cdh_config.R"))
library(terra)

# =============================================================================
# grouping_schemes.R -- group providers for the grouped analyses
#
# Defines one "group provider" per grouping scheme (dryness / pft) behind a
# single get_group_provider() dispatcher, so a script pools cells by group via:
#
#   source(file.path(cdh$code_dir, "5_grouped_analyses/shared/grouping_schemes.R"))
#   provider <- get_group_provider("dryness")
#   cell_group <- provider$cell_group[cell_id]     # cell_id: row-major, 1440x720
#
# PROVIDER CONTRACT -- a plain list:
#   scheme         "dryness" | "pft" -- used in filenames/captions
#   cell_group     character vector, length 1,036,800 (1440x720, row-major,
#                  same cell_id convention as apply_to_raster_blocks() and
#                  every other script in this project), NA where unclassified
#   levels         character vector, default display order (code form) --
#                  a FALLBACK order only; downstream scripts remain free to
#                  re-factor() with their own ordering (size-sorted, H-peak-
#                  sorted, a fixed block list, ...), exactly as they already
#                  do today. The provider does not own visual ordering.
#   labels         named vector: code -> display name (names(labels) == levels)
#   group_col      "group" -- the group column name used by the consumer scripts
#   isolate_levels character vector of codes that deserve their own scale/row
#                  in scripts that support it (the ridgeline scripts) --
#                  character(0) if the scheme has no such special case.
#                  OPT-IN, not required.
#   source_note    one-line provenance string for figure captions
# =============================================================================

GRID_DIM   <- c(720, 1440)         # nrow, ncol -- the project's standard 0.25 deg grid
GRID_NCELL <- prod(GRID_DIM)

# -----------------------------------------------------------------------
# Validate a provider against the contract above -- called at the end of
# every get_*_provider() so a broken provider fails loudly at construction
# time, not silently three scripts downstream.
# -----------------------------------------------------------------------
validate_group_provider <- function(provider, ncell = GRID_NCELL) {
  required <- c("scheme", "cell_group", "levels", "labels", "group_col",
                "isolate_levels", "source_note")
  missing <- setdiff(required, names(provider))
  if (length(missing) > 0)
    stop("group provider missing field(s): ", paste(missing, collapse = ", "))
  if (length(provider$cell_group) != ncell)
    stop(sprintf("group provider '%s': cell_group has length %d, expected %d",
                  provider$scheme, length(provider$cell_group), ncell))
  observed <- unique(provider$cell_group[!is.na(provider$cell_group)])
  bad <- setdiff(observed, provider$levels)
  if (length(bad) > 0)
    stop(sprintf("group provider '%s': cell_group has value(s) not in levels: %s",
                  provider$scheme, paste(bad, collapse = ", ")))
  if (!setequal(names(provider$labels), provider$levels))
    stop(sprintf("group provider '%s': names(labels) must match levels exactly", provider$scheme))
  if (!all(provider$isolate_levels %in% provider$levels))
    stop(sprintf("group provider '%s': isolate_levels must be a subset of levels", provider$scheme))
  invisible(TRUE)
}

# -----------------------------------------------------------------------
# Shared cell-area helper (km^2). Not grouping-specific -- any raster on
# the standard grid gives the same answer -- but every script that computes
# grouped statistics needs it. Computed once and cached (mask = FALSE: area
# must come from cell geometry alone, independent of any data mask; with
# mask = TRUE every cell that is NA in the template would get no area).
# -----------------------------------------------------------------------
cell_area_km2 <- function(
    template_path = cdh$grid_file,
    cache_path     = file.path(cdh$rdata_dir, "cell_area_km2.rds"),
    use_cache      = TRUE
) {
  if (use_cache && file.exists(cache_path)) return(readRDS(cache_path))
  r <- rast(template_path)
  stopifnot(dim(r)[1:2] == GRID_DIM)
  area <- values(cellSize(r, unit = "km", mask = FALSE))[, 1]
  if (use_cache) {
    dir.create(dirname(cache_path), recursive = TRUE, showWarnings = FALSE)
    saveRDS(area, cache_path)
  }
  area
}

# =============================================================================
# DRYNESS provider -- Budyko-type long-term dryness index, cut into ordinal
# classes (continuous raster -> binned). This provider is for the dry-event
# grouping use case specifically, and stays parameterized.
# =============================================================================
get_dryness_provider <- function(
    di_path        = cdh$dryness_file,
    rho_Lv         = 2.45e9,   # J/m^3 (water density x latent heat of vaporization)
    dryness_breaks = c(0, 0.7, 1.2, 2, Inf),
    dryness_labels = c("<0.7", "0.7-1.2", "1.2-2", ">2")   # ordinal, driest class last
) {
  r <- rast(di_path) / rho_Lv
  stopifnot(dim(r)[1:2] == GRID_DIM)
  r[r < 0] <- NA   # negative values are precip-sign artefacts (ocean/ice)
  dryness_vec <- values(r)[, 1]
  group_vec <- cut(dryness_vec, breaks = dryness_breaks, right = FALSE,
                    include.lowest = TRUE, labels = dryness_labels)

  provider <- list(
    scheme         = "dryness",
    cell_group     = as.character(group_vec),
    levels         = dryness_labels,
    labels         = setNames(dryness_labels, dryness_labels),
    group_col      = "group",
    isolate_levels = character(0),   # no class gets special-cased for dryness
    source_note    = sprintf("Budyko-type dryness index (net radiation / rho*Lv-adjusted precip), 1980-2019 mean, breaks=%s",
                              paste(dryness_breaks, collapse = ","))
  )
  validate_group_provider(provider)
  provider
}

# =============================================================================
# PFT provider -- ESA-CCI 14-PFT fractional cover, long-term (1992-2022)
# mean, grouped into 7 classes (Needleleaf/Broadleaf x Deciduous/Evergreen
# forest, Crops, Grasses, Other Short Vegetation) via dominant-class argmax,
# with a "Mixed / Co-dominant" catch-all when the top-2 vegetated fractions
# are within close_margin of each other. Band mapping (checked 2026-09-14):
# Crops = Managed_grasses per ESA-CCI's own definition; the 4 shrub bands
# summed into Other Short Vegetation.
#
# Two data gotchas this function bakes in the fix for:
#  1. terra::varnames() is per-SOURCE-VARIABLE (length 15), not per-layer
#     (nlyr = 465 = 15 vars x 31 yrs) -- selecting a variable's 31 layers via
#     varnames(r) == v silently recycles/misaligns. Layers are selected via
#     names(r) (e.g. "Bare_soil_4") with the trailing "_<n>" stripped instead.
#  2. This product encodes "0% cover of this class" as NA, not 0 (confirmed:
#     a mid-Pacific cell has Water = 1, all 13 other bands NA). NA is filled
#     with 0 PER BAND before averaging across years and before summing
#     sub-bands into a group -- na.rm alone, or a plain "+", would silently
#     understate/zero out real cover.
#
# Static long-term mean (not per-decade) per user decision 2026-09-08 --
# mirrors dryness's "one fixed label per cell for the whole analysis"
# shape, and is the only shape dry_event_stats.R's per-decade join needs.
#
# Expensive (465-layer read + reduction) relative to dryness -- cached
# to cache_path, keyed on pft_path/close_margin so a re-tuned close_margin
# (or a future re-pointed pft_path) can't silently reuse a stale cache.
# =============================================================================
get_pft_provider <- function(
    pft_path     = cdh$pft_file,
    close_margin = 0.05,
    cache_path   = file.path(cdh$rdata_dir, "group_provider_pft.rds"),
    use_cache    = TRUE
) {
  if (use_cache && file.exists(cache_path)) {
    cached <- tryCatch(readRDS(cache_path), error = function(e) NULL)
    if (!is.null(cached) && identical(cached$pft_path, pft_path) &&
        identical(cached$close_margin, close_margin)) {
      return(cached$provider)
    }
  }

  r <- rast(pft_path)
  stopifnot(dim(r)[1:2] == GRID_DIM)

  all_vars <- c("Bare_soil", "Built", "Managed_grasses", "Natural_grasses", "Snow_ice",
                "Water", "BD_trees", "BE_trees", "ND_trees", "NE_trees",
                "BD_shrubs", "BE_shrubs", "ND_shrubs", "NE_shrubs")
  layer_var <- sub("_[0-9]+$", "", names(r))   # gotcha #1 fix -- see header comment
  stopifnot(all(table(layer_var)[all_vars] == 31))

  cat("get_pft_provider(): computing 1992-2022 long-term mean per band (",
      length(all_vars), "bands x 31 yrs) -- this is the slow path, cached after...\n")
  mean_rast <- rast(lapply(all_vars, function(v) {
    sub_r <- r[[layer_var == v]]
    sub_r[is.na(sub_r)] <- 0   # gotcha #2 fix -- see header comment
    mean(sub_r)
  }))
  names(mean_rast) <- all_vars
  rm(r); gc()

  veg_names <- c("Needleleaf Deciduous Forest", "Needleleaf Evergreen Forest",
                 "Broadleaf Deciduous Forest", "Broadleaf Evergreen Forest",
                 "Crops", "Grasses", "Other Short Vegetation")
  nonveg_names <- c("Bare_soil", "Built", "Snow_ice", "Water")

  veg_stack <- c(
    mean_rast[["ND_trees"]], mean_rast[["NE_trees"]],
    mean_rast[["BD_trees"]], mean_rast[["BE_trees"]],
    mean_rast[["Managed_grasses"]], mean_rast[["Natural_grasses"]],
    mean_rast[["BD_shrubs"]] + mean_rast[["BE_shrubs"]] +
      mean_rast[["ND_shrubs"]] + mean_rast[["NE_shrubs"]]
  )
  names(veg_stack) <- veg_names
  full_stack <- c(veg_stack, mean_rast[[nonveg_names]])   # 11 layers: 7 veg + 4 non-veg

  m_all <- values(full_stack)
  m_veg <- m_all[, 1:7, drop = FALSE]
  all_na_row <- apply(m_all, 1, function(x) all(is.na(x)))

  rank1_of <- function(m) {
    mr <- m
    mr[is.na(mr)] <- -1
    idx1 <- max.col(mr, ties.method = "first")
    val1 <- mr[cbind(seq_len(nrow(mr)), idx1)]
    mr2  <- mr
    mr2[cbind(seq_len(nrow(mr)), idx1)] <- -Inf
    idx2 <- max.col(mr2, ties.method = "first")
    val2 <- mr2[cbind(seq_len(nrow(mr)), idx2)]
    list(idx1 = idx1, val1 = val1, idx2 = idx2, val2 = val2)
  }
  rk_all <- rank1_of(m_all)
  rk_veg <- rank1_of(m_veg)

  is_veg_dominant <- rk_all$idx1 <= 7
  margin_veg <- rk_veg$val1 - rk_veg$val2
  is_close   <- is_veg_dominant & !all_na_row & (margin_veg < close_margin)

  class_label <- rep(NA_character_, nrow(m_all))
  assign_veg  <- is_veg_dominant & !all_na_row & !is_close
  class_label[assign_veg] <- veg_names[rk_veg$idx1[assign_veg]]
  class_label[is_veg_dominant & !all_na_row & is_close] <- "Mixed / Co-dominant"
  # else (non-vegetated-dominant, or the never-actually-occurring all-NA case) -> stays NA

  class_levels <- c(veg_names, "Mixed / Co-dominant")

  provider <- list(
    scheme         = "pft",
    cell_group     = class_label,
    levels         = class_levels,
    labels         = setNames(class_levels, class_levels),
    group_col      = "group",
    isolate_levels = character(0),   # no class special-cased (per plan open item -- revisit per migrated script if needed)
    source_note    = sprintf("ESA-CCI 14-PFT (%s), 1992-2022 mean, dominant-class argmax into 7 classes, top-2 margin < %.2f -> Mixed/Co-dominant",
                              basename(pft_path), close_margin)
  )
  validate_group_provider(provider)

  if (use_cache) {
    dir.create(dirname(cache_path), recursive = TRUE, showWarnings = FALSE)
    saveRDS(list(provider = provider, pft_path = pft_path, close_margin = close_margin), cache_path)
    cat("get_pft_provider(): cached to", cache_path, "\n")
  }
  provider
}

# =============================================================================
# Dispatcher
# =============================================================================
get_group_provider <- function(scheme = c("dryness", "pft"), ...) {
  scheme <- match.arg(scheme)
  switch(scheme,
         dryness = get_dryness_provider(...),
         pft     = get_pft_provider(...))
}
