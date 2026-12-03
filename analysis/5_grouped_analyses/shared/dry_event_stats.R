# paths: analysis/paths.env (run from the repository root, or set CDH_ROOT)
source(file.path(Sys.getenv("CDH_ROOT", "."), "analysis", "cdh_config.R"))
library(terra)
library(data.table)

source(file.path(cdh$code_dir, "5_grouped_analyses/shared/grouping_schemes.R"))

# =============================================================================
# Generic per-group, per-decade "dry-event footprint" statistics, for any
# group provider from grouping_schemes.R.
#
# 2026-08-25: this project used to EXCLUDE groups from plots below either a
# spatial-area threshold or a dryness-fraction threshold. Per user request
# that filtering is gone -- every group a provider defines is always shown
# in every group-faceted figure in this project. In its place, two
# informational numbers are ANNOTATED (never used to drop a group) on every
# plot that shows per-group statistics, computed here so every script agrees
# on their exact definition:
#
#   pct_dry_area : this group's share (%) of THAT DECADE's total classified
#                  land area that had >=1 dry event -- i.e. among only the
#                  land that dried out at all that decade, how big a slice
#                  is this group. NOT a within-group fraction (a small group
#                  that dried out completely can still have a small
#                  pct_dry_area just because other groups are larger/drier
#                  overall).
#   n_cells_dry  : the absolute number of this group's grid cells with >=1
#                  dry event that decade -- the actual sample size feeding a
#                  group-level statistic in scripts that pool by dry event
#                  (dry_peak_lineplots_*.R, weeks_prior_peak_barplot_*.R).
#                  Scripts that pool by some other per-cell variable should
#                  keep showing THEIR OWN valid-cell count for "n
#                  contributing to this statistic" alongside pct_dry_area
#                  from here, since that's the true N behind their own
#                  boxes -- pct_dry_area is still sourced from dry events
#                  specifically, for one consistent "how much of the global
#                  dry picture does this group represent" number
#                  project-wide, independent of which particular downstream
#                  variable a given script happens to plot.
#
# Cells the provider leaves unclassified (NA in cell_group -- e.g. dryness
# NA-DI artefacts, PFT non-vegetated-dominant cells) are dropped throughout.
#
# Every (group, decade) combination in provider$levels x decades is always
# returned, even with zero events (n_cells_dry = 0, pct_dry_area = 0) --
# callers should render that as a blank/empty panel or a "0.0% / n=0" label,
# not drop the group.
# =============================================================================

compute_dry_event_stats <- function(
    provider,
    decades    = c("80", "90", "00", "10"),
    peaks_path = file.path(cdh$rdata_dir, "dry_peaks_80_90_00_10.RData")
) {
  decade_label <- c("80" = "1980s", "90" = "1990s", "00" = "2000s", "10" = "2010s")
  stopifnot(all(decades %in% names(decade_label)))

  cell_group <- provider$cell_group
  area_vec   <- cell_area_km2()   # same 1440x720 grid for every scheme -- shared, cached helper

  # Load into a throwaway environment so this can be called after a caller
  # script has already loaded (and possibly renamed/rm'd) its own
  # dry_events_* objects, without colliding with them.
  e <- new.env()
  load(peaks_path, envir = e)
  decade_objs <- mget(paste0("dry_events_", decades), envir = e)
  names(decade_objs) <- decades

  out <- rbindlist(lapply(names(decade_objs), function(d) {
    evlist <- decade_objs[[d]]
    has_ev <- vapply(evlist, function(x) is.data.frame(x$result) && nrow(x$result) > 0, logical(1))
    sub    <- evlist[has_ev]
    cell_ids <- vapply(sub, function(x) x$cell_id, numeric(1))

    dt <- data.table(cell_id = cell_ids, group = cell_group[cell_ids], area = area_vec[cell_ids])
    dt <- dt[!is.na(group)]

    total_dry_area <- sum(dt$area)   # denominator: ALL groups' dry-affected area this decade
    by_grp <- dt[, .(n_cells_dry = .N, dry_area_km2 = sum(area)), by = group]
    by_grp[, pct_dry_area := if (total_dry_area > 0) 100 * dry_area_km2 / total_dry_area else 0]
    by_grp[, decade := decade_label[d]]
    by_grp
  }))

  full <- CJ(group = provider$levels, decade = decade_label[decades])
  out  <- merge(full, out, by = c("group", "decade"), all.x = TRUE)
  out[is.na(n_cells_dry), `:=`(n_cells_dry = 0L, dry_area_km2 = 0, pct_dry_area = 0)]
  out[, decade := factor(decade, levels = decade_label[decades])]
  out[, group  := factor(group,  levels = provider$levels)]
  setorder(out, group, decade)
  out[]
}

# Compact one-line label, e.g. "23.1% dry-affected land, n=2,885 cells" --
# used identically wherever a script annotates a panel/line/box with these
# two numbers, so the wording never drifts between scripts.
format_dry_event_label <- function(pct_dry_area, n_cells_dry) {
  sprintf("%.1f%% dry-affected land · n=%s cells", pct_dry_area,
          format(n_cells_dry, big.mark = ","))
}
