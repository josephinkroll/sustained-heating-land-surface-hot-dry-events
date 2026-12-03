# paths: analysis/paths.env (run from the repository root, or set CDH_ROOT)
source(file.path(Sys.getenv("CDH_ROOT", "."), "analysis", "cdh_config.R"))
library(data.table)

# =============================================================================
# Per-occurrence FLUXCOM-H onset / persistence differences, tagged with the
# weeks-before-peak offset -- colour input for the weeks-prior-peak barplot
# (weeks_prior_peak_barplot_dryness_fluxcom.R). FLUXCOM counterpart of
# dryness_offset_diffs.R, same reconstruction and validation logic.
#
# fluxcom_SoMo_events.R runs diff_hmvar() per grid cell on adj_H_rast_10
# (FLUXCOM 8-daily H mapped onto the 522 SoMo weeks by nearest date) at the
# SoMo-based hot weeks, and keeps the full `diffs` vector per cell in
# hot_weeks_10_FluxCom_SoMo.RData, but without the dry-event offset. This
# script pairs every diff with its dry event's peak (same flatten order and
# >= 2 / <= n_time filter as diff_hmvar), offset = week - peak, and
# hard-validates every cell: reconstructed count == length(diffs), and
# median(diffs) == the stored per-cell median.
#
# Units: diff_value must already be W m-2 (FLUXCOM H is MJ m-2 d-1; the
# x 1e6/86400 conversion belongs in fluxcom_SoMo_events.R, before
# diff_hmvar). The barplot core only converts snr, so a missed conversion
# would plot MJ values under a "W/m2" legend. The magnitude check below
# stops on that (median |diff| is ~0.34 in MJ m-2 d-1 vs ~3 in W m-2).
#
# Outputs (Rdata/cDH/revisions/):
#   offset_diffs_H_FluxCom.rds  data.table(cell_id, event_idx, category, offset, diff_value)
#   somo_events_10.RData        dry_events_10 + hot_weeks_10 only (SoMo-based): the
#                               barplot's peaks_path / hot_weeks_path. Loading the full
#                               save.image() file inside the barplot core would pull
#                               ~40 unrelated objects into the core's function scope.
# =============================================================================

RDATA   <- file.path(cdh$rdata_dir, "hot_weeks_10_FluxCom_SoMo.RData")
OUT_DIR <- cdh$rdata_dir
VAR     <- "H_FluxCom"   # -> offset_diffs_H_FluxCom.rds, = plot_variable in the driver

message("loading ", RDATA, " ...")
e <- new.env(); load(RDATA, envir = e)
dry_events_10 <- e$dry_events_10
hot_weeks_10  <- e$hot_weeks_10
N_TIME <- length(e$time_idx)   # 522 SoMo weeks = nlyr(adj_H_rast_10)
stopifnot(length(dry_events_10) == length(hot_weeks_10), N_TIME == 522L)

# One (event_idx, offset) per element of unlist(<type> week list), post-filter,
# aligned 1:1 with diff_hmvar()'s `diffs` vector.
reconstruct_one <- function(cid, dd, week_type) {
  wk_list <- hot_weeks_10[[cid]]$result[[week_type]]
  peaks   <- dry_events_10[[cid]]$result$peak
  if (!is.list(wk_list)) wk_list <- as.list(wk_list)
  stopifnot(length(wk_list) == length(peaks))

  flat_wk    <- unlist(wk_list)
  flat_peak  <- rep(peaks,              lengths(wk_list))
  flat_event <- rep(seq_along(wk_list), lengths(wk_list))

  keep <- !is.na(flat_wk) & flat_wk >= 2L & flat_wk <= N_TIME
  flat_wk <- flat_wk[keep]; flat_peak <- flat_peak[keep]; flat_event <- flat_event[keep]

  if (length(flat_wk) != length(dd))
    stop(sprintf("cell %d [%s]: reconstructed %d weeks vs %d diffs",
                 cid, week_type, length(flat_wk), length(dd)))

  data.table(cell_id = cid, event_idx = flat_event,
             offset = flat_wk - flat_peak, diff_value = dd)
}

reconstruct_type <- function(week_type) {
  lst <- e[[sprintf("diff_h_10_%s", week_type)]]
  out <- vector("list", length(lst))
  n_seen <- 0L; n_skip <- 0L
  for (i in seq_along(lst)) {
    el <- lst[[i]]
    if (is.null(el)) next
    stopifnot(el$cell_id == i)                               # list is cell-id-indexed
    dd <- el$result$diffs
    if (length(dd) == 1L && is.na(dd)) { n_skip <- n_skip + 1L; next }   # diff_hmvar fill_val
    if (!isTRUE(all.equal(median(dd, na.rm = TRUE), el$result$median, tolerance = 1e-8)))
      stop(sprintf("cell %d [%s]: median mismatch %.10g vs %.10g",
                   i, week_type, median(dd, na.rm = TRUE), el$result$median))
    out[[i]] <- reconstruct_one(i, dd, week_type)
    n_seen <- n_seen + 1L
  }
  res <- rbindlist(out)
  res[, category := week_type]
  message(sprintf("  %-11s : %d cells, %d rows (%d cells skipped: all-NA diffs)",
                  week_type, n_seen, nrow(res), n_skip))
  res[]
}

dt <- rbindlist(list(reconstruct_type("onset"), reconstruct_type("persistence")))
setcolorder(dt, c("cell_id", "event_idx", "category", "offset", "diff_value"))
setorder(dt, cell_id, category, event_idx, offset)

med_abs <- median(abs(dt$diff_value), na.rm = TRUE)
if (med_abs < 1)
  stop(sprintf(paste0("median |diff| = %.3f looks like MJ m-2 d-1, not W m-2: apply the x 1e6/86400 ",
                      "conversion in fluxcom_SoMo_events.R, rerun it, then rerun this script"), med_abs))

out_path <- file.path(OUT_DIR, sprintf("offset_diffs_%s.rds", VAR))
saveRDS(dt, out_path)
message(sprintf("  -> %s  (%d rows, %d cells, offset range %d..%d, diff range %.4g..%.4g W/m2, median |diff| %.2f)",
                out_path, nrow(dt), uniqueN(dt$cell_id),
                min(dt$offset), max(dt$offset),
                min(dt$diff_value, na.rm = TRUE), max(dt$diff_value, na.rm = TRUE), med_abs))

events_path <- file.path(OUT_DIR, "somo_events_10.RData")
save(dry_events_10, hot_weeks_10, file = events_path)
message("  -> ", events_path)
message("done")
