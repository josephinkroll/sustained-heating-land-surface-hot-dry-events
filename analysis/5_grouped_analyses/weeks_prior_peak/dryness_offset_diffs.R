# paths: analysis/paths.env (run from the repository root, or set CDH_ROOT)
source(file.path(Sys.getenv("CDH_ROOT", "."), "analysis", "cdh_config.R"))
library(data.table)

# =============================================================================
# Per-occurrence heat-onset / persistence differences, tagged with the
# weeks-before-peak offset -- input for weeks_prior_peak_barplot_core.R
# (segment colours).
#
# diff_hm_var.R runs diff_hmvar() per grid cell:
#     diffs <- x[wks] - x[wks - 1]        # x = weekly EF / H / snr series
#     wks   <- unlist(hot_weeks_result[[week_type]])   # onset or persistence weeks
#     wks   <- wks[!is.na(wks) & wks >= 2 & wks <= n_time]
# and exports ONLY median(diffs) per cell to diff_<var>_<type>.nc. The full
# `diffs` vector survives only in diff_hm_var.RData, and it is NOT tagged with
# an offset (diff_hmvar never sees the dry-event peak).
#
# This script reconstructs the offset for every diff: flatten
# hot_weeks_10[[cell]]$result[[type]] in the SAME order diff_hmvar does, pair
# each week with its dry event's peak (dry_events_10[[cell]]$result$peak),
# replay the >= 2 / <= n_time filter, offset = week - peak. Every cell is
# hard-validated: reconstructed count == length(diffs), and
# median(diffs) == the exported per-cell median.
#
# diff_hm_var.RData verified 2026-09-08: its dry_events_10 / hot_weeks_10 are
# identical() to the standalone dry_peaks_/hot_weeks_ files the barplot uses.
#
# Output: offset_diffs_<VAR>.rds -- data.table(cell_id, event_idx, category,
# offset, diff_value), diff_value in each file's native units (snr in
# J/m^2/day; the barplot applies /86400 -> W/m^2, same as elsewhere).
# =============================================================================

RDATA   <- file.path(cdh$rdata_dir, "diff_hm_var.RData")
OUT_DIR <- cdh$rdata_dir
N_TIME  <- 523L          # nlyr of w_ef_10.nc / sshf_10.nc / w_snr_10.nc (all 523)
VARS    <- c("EF", "H", "snr")

message("loading ", RDATA, " ...")
e <- new.env(); load(RDATA, envir = e)
dry_events <- e$dry_events_10
hot_weeks  <- e$hot_weeks_10
stopifnot(length(dry_events) == length(hot_weeks))

# One (event_idx, offset) per element of unlist(<type> week list), post-filter,
# aligned 1:1 with diff_hmvar()'s `diffs` vector.
reconstruct_one <- function(cid, dd, week_type) {
  if (length(dd) == 1L && is.na(dd)) return(NULL)          # diff_hmvar fill_val

  wk_list <- hot_weeks[[cid]]$result[[week_type]]
  peaks   <- dry_events[[cid]]$result$peak
  if (!is.list(wk_list)) wk_list <- as.list(wk_list)
  stopifnot(length(wk_list) == length(peaks))

  flat_wk    <- unlist(wk_list)
  flat_peak  <- rep(peaks,               lengths(wk_list))
  flat_event <- rep(seq_along(wk_list),  lengths(wk_list))

  keep <- !is.na(flat_wk) & flat_wk >= 2L & flat_wk <= N_TIME
  flat_wk <- flat_wk[keep]; flat_peak <- flat_peak[keep]; flat_event <- flat_event[keep]

  if (length(flat_wk) != length(dd))
    stop(sprintf("cell %d [%s]: reconstructed %d weeks vs %d diffs",
                 cid, week_type, length(flat_wk), length(dd)))

  data.table(cell_id = cid, event_idx = flat_event,
             offset = flat_wk - flat_peak, diff_value = dd)
}

reconstruct_var <- function(VAR, week_type) {
  lst <- e[[sprintf("diff_%s_10_%s", VAR, week_type)]]
  out <- vector("list", length(lst))
  n_seen <- 0L; n_skip <- 0L
  for (i in seq_along(lst)) {
    el <- lst[[i]]
    if (is.null(el)) next
    stopifnot(el$cell_id == i)                              # list is cell-id-indexed
    dd <- el$result$diffs
    if (length(dd) == 1L && is.na(dd)) { n_skip <- n_skip + 1L; next }
    # median integrity check (diff_hmvar: median(diffs, na.rm = TRUE))
    if (!isTRUE(all.equal(median(dd, na.rm = TRUE), el$result$median, tolerance = 1e-8)))
      stop(sprintf("cell %d [%s/%s]: median mismatch %.10g vs %.10g",
                   i, VAR, week_type, median(dd, na.rm = TRUE), el$result$median))
    out[[i]] <- reconstruct_one(i, dd, week_type)
    n_seen <- n_seen + 1L
  }
  res <- rbindlist(out)
  res[, category := week_type]
  message(sprintf("  %s / %-11s : %d cells, %d rows (%d cells skipped: all-NA diffs)",
                  VAR, week_type, n_seen, nrow(res), n_skip))
  res[]
}

for (VAR in VARS) {
  message("== ", VAR, " ==")
  dt <- rbindlist(list(reconstruct_var(VAR, "onset"),
                       reconstruct_var(VAR, "persistence")))
  setcolorder(dt, c("cell_id", "event_idx", "category", "offset", "diff_value"))
  setorder(dt, cell_id, category, event_idx, offset)
  out_path <- file.path(OUT_DIR, sprintf("offset_diffs_%s.rds", VAR))
  saveRDS(dt, out_path)
  message(sprintf("  -> %s  (%d rows, %d cells, offset range %d..%d, diff range %.4g..%.4g)",
                  out_path, nrow(dt), uniqueN(dt$cell_id),
                  min(dt$offset), max(dt$offset),
                  min(dt$diff_value, na.rm = TRUE), max(dt$diff_value, na.rm = TRUE)))
}

message("done")
