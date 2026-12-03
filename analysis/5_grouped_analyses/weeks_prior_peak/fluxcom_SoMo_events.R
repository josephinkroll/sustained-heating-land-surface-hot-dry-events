
# paths: analysis/paths.env (run from the repository root, or set CDH_ROOT)
source(file.path(Sys.getenv("CDH_ROOT", "."), "analysis", "cdh_config.R"))
library(terra)
library(ncdf4)
library(data.table)

base         <- cdh$weekly_dir
ref_time_idx <- time(rast(file.path(base, "era5land_sm/wsmtot_19802019_masked.nc")))
idx_10 <- as.Date(ref_time_idx) >= as.Date("2010-01-01") & as.Date(ref_time_idx) <= as.Date("2019-12-31")

# ---- helpers -----------------------------------------------------------------
file.path(base, "t2m_mean/freeze_mask_filled_10.nc")
# Writes r's idx-selected layers to path, skipping if the file already exists.
save_subset <- function(r, idx, path) {
  if (!file.exists(path))
    writeCDF(r[[which(idx)]], path, overwrite = TRUE, compression = 2,
             chunksizes = c(ncol(r), nrow(r), 1))
}
t2m_mask <- rast(file.path(base, "t2m_mean/freeze_mask_filled.nc"))
save_subset(t2m_mask, idx_10, file.path(base, "t2m_mean/freeze_mask_filled_10.nc"))

compute_perc <- function(x) {
  n <- sum(!is.na(x))                   # valid observations for this cell
  if (n == 0 || n < 0.5*length(x)) return(rep(NA_real_, length(x)))
  rank(x, ties.method = "max", na.last = "keep") / n * 100
}
SMtot_rast <- rast(file.path(cdh$weekly_dir, "somo_sm/wsmtot_20102019_masked.nc"))
time_idx <- time(SMtot_rast)
SM_pct <- app(SMtot_rast, compute_perc)
names(SM_pct) <- time_idx

# Read the t2m percentile series straight into memory. terra::values() on this
# deflated, time-chunked .nc decompresses one band at a time (~25 s per 10-row
# block); ncvar_get pulls the whole array in one pass (~12 s) and
# apply_to_raster_blocks then slices it from RAM. File lon is ascending and lat
# north-first, matching terra's cell order, so matrix(a, ncol = ntime) maps in
# without any flip (verified against a direct terra read: max abs diff 0).
t2m_pct_path   <- file.path(base, "t2m_max/t2m_max_pct_10.nc")
t2m_max_pct_10 <- rast(t2m_pct_path)                       # grid / extent / crs / time
nc <- nc_open(t2m_pct_path)
values(t2m_max_pct_10) <- matrix(ncvar_get(nc, "t2m_max_pct_10"),
                                 ncol = nlyr(t2m_max_pct_10))
nc_close(nc)

# t2m_max_pct_10's own 50%-valid-data gate was evaluated over the full
# 1980-2019 record (compute_perc() applied before subsetting to 2010s in
# dryevents_detection.R), while SM_pct's gate above is evaluated over the
# 2010s alone. Cells sitting near that 50% line can pass one window and fail
# the other -- almost entirely thawing-permafrost cells whose 2010s valid
# fraction exceeds their 40-year average. Rather than let SoMo register dry
# events at cells the temperature record doesn't cover, cap SoMo's domain to
# a subset of it: wherever t2m_max_pct_10 is NA for every week, null out
# SM_pct there too, so the 2010s-only analysis never covers more grid cells
# than the complete 40-year analysis already does.
t2m_allna <- app(t2m_max_pct_10, function(x) as.numeric(all(is.na(x))))
SM_pct    <- mask(SM_pct, t2m_allna, maskvalues = 1)


detect_dry <- function(x, t) { #function to determine the peaks dry event
  # Handle edge case: no valid observations
  if(sum(!is.na(x)) == 0) return(NA)
  
  output <- data.frame(start = integer(), peak = integer(), end = integer())
  count <- 1
  
  # If no weeks below threshold, return 0 events
  dry_indices <- which(x <= t)
  if(length(dry_indices) == 0) return(as.numeric(0))
  
  # Main detection loop
  repeat {
    # Find all remaining weeks below threshold
    dry_indices <- which(x <= t)
    
    # Break if no more dry weeks
    if(length(dry_indices) == 0) break
    
    # Find the driest week (minimum SM value) - O(n) instead of O(n log n)
    dry_index <- dry_indices[which.min(x[dry_indices])]
    
    # Find start boundary: go backwards until SM >= 10, NA, or series start
    start_idx <- dry_index
    i <- dry_index - 1
    while(i >= 1) {
      value <- x[i]
      if(is.na(value) || value >= 10) break
      start_idx <- i
      i <- i - 1
    }
    
    # Find end boundary: go forwards until SM >= 10, NA, or series end
    end_idx <- dry_index
    i <- dry_index + 1
    while(i <= length(x)) {
      value <- x[i]
      if(is.na(value) || value >= 10) break
      end_idx <- i
      i <- i + 1
    }
    
    # Save start, peak, and end indices
    output[count, ] <- c(start_idx, dry_index, end_idx)
    
    # Mark the entire event as NaN (prevents re-detection)
    x[start_idx:end_idx] <- NaN
    count <- count + 1
  }
  
  return(output)
} 




# paralleized apply to raster function: 
apply_to_raster_blocks <- function(raster, fun, block_size = 10, context = NULL, n_cores = 1, ...) {
  n_rows     <- nrow(raster)
  n_cols     <- ncol(raster)
  extra_args <- list(...)

  # If context is the output of apply_to_raster_blocks (a list of
  # list(cell_id=..., result=...) entries, possibly with NULL gaps), re-index
  # it by cell_id and unwrap result so context[[cell_id]] gives the value directly.
  if (!is.null(context) && length(context) > 0L) {
    non_null <- Filter(Negate(is.null), context)
    if (length(non_null) > 0L && is.list(non_null[[1L]]) && !is.null(non_null[[1L]]$cell_id)) {
      max_id     <- max(sapply(non_null, function(x) x$cell_id))
      ctx_lookup <- vector("list", max_id)
      for (item in non_null) ctx_lookup[[item$cell_id]] <- item$result
      context <- ctx_lookup
    }
  }

  row_starts <- seq(1, n_rows, by = block_size)
  n_blocks   <- length(row_starts)

  # Computation only — receives a plain matrix, never touches the raster object
  process_block <- function(block) {
    block_results <- vector("list", nrow(block$v))
    for (j in seq_len(nrow(block$v))) {
      cell_id   <- block$cell_start + j - 1L
      call_args <- if (is.null(context)) {
        c(list(block$v[j, ]), extra_args)
      } else {
        c(list(block$v[j, ], context[[cell_id]]), extra_args)
      }
      result <- do.call(fun, call_args)

      if (!is.null(result) && !(inherits(result, "data.frame") && nrow(result) == 0L)) {
        block_results[[j]] <- list(cell_id = cell_id, result = result)
      }
    }
    block_results
  }

  all_results <- list()

  # Process n_cores blocks at a time: read sequentially, compute in parallel
  batch_starts <- seq(1, n_blocks, by = max(1L, n_cores))

  for (bi in seq_along(batch_starts)) {
    batch_idx <- seq(batch_starts[bi], min(batch_starts[bi] + n_cores - 1L, n_blocks))

    # Sequential I/O: read each block as a plain matrix in the parent process
    batch_blocks <- lapply(batch_idx, function(b) {
      start_row <- row_starts[b]
      end_row   <- min(start_row + block_size - 1L, n_rows)
      list(
        v          = terra::values(raster, row = start_row, nrows = end_row - start_row + 1L),
        start_row  = start_row,
        end_row    = end_row,
        cell_start = (start_row - 1L) * n_cols + 1L
      )
    })

    # Parallel compute: workers only see plain R matrices, no terra object
    batch_results <- if (n_cores > 1) {
      parallel::mclapply(batch_blocks, process_block, mc.cores = n_cores)
    } else {
      lapply(batch_blocks, process_block)
    }

    # Report progress and accumulate results
    for (k in seq_along(batch_idx)) {
      b <- batch_idx[k]
      cat("Processed rows", row_starts[b], "to",
          min(row_starts[b] + block_size - 1L, n_rows),
          sprintf("[batch %d/%d]\n", bi, length(batch_starts)))
    }

    all_results <- c(all_results, do.call(c, batch_results))
  }

  Filter(Negate(is.null), all_results)
}

dry_events_10 <- apply_to_raster_blocks(SM_pct, detect_dry, block_size = 10, t = 5, n_cores = 5)


detect_and_classify_hot_weeks <- function(temp, dry_events, t = 95) {

  # Return empty result if temperature series is all NA, or if detect_dry()
  # found no events (returned 0), found an empty data.frame, or returned NULL
  no_events <- is.null(dry_events) ||
               (length(dry_events) == 1L && is.na(dry_events)) ||
               (is.numeric(dry_events) && length(dry_events) == 1L && dry_events == 0) ||
               (is.data.frame(dry_events) && nrow(dry_events) == 0L)

  if (all(is.na(temp)) || no_events) {
    return(list(onset = list(), persistence = list()))
  }

  # Pre-allocate one slot per dry event for each category
  n_events    <- nrow(dry_events)
  onset       <- vector("list", n_events)
  persistence <- vector("list", n_events)

  for (e in seq_len(n_events)) {

    # Extract start and peak index of this dry event; skip if either is missing
    ds <- dry_events$start[e]
    dp <- dry_events$peak[e]
    if (is.na(ds) || is.na(dp)) next

    # Find indices of weeks within the onset window (dry start → dry peak)
    # where temperature exceeds the threshold; offset back to full-series indexing
    hot_idx <- which(temp[ds:dp] >= t) + ds - 1L
    if (length(hot_idx) == 0L) next

    # Weeks at index < 3 cannot have a valid 2-step lookback, so drop them
    hot_idx <- hot_idx[hot_idx >= 3L]
    if (length(hot_idx) == 0L) next

    # Retrieve temperature values for the one and two weeks prior to each hot week
    prev1 <- temp[hot_idx - 1L]
    prev2 <- temp[hot_idx - 2L]

    # Exclude hot weeks where either lookback value is missing (is.na catches NaN too)
    valid <- !is.na(prev1) & !is.na(prev2)

    # Persistence: heat was already present — at least one of the two preceding weeks >= t
    # Onset: heat newly arrived — both preceding weeks were below t
    persistence[[e]] <- hot_idx[valid & (prev1 >= t | prev2 >= t)]
    onset[[e]]       <- hot_idx[valid & (prev1 < t  & prev2 < t )]
  }

  return(list(onset = onset, persistence = persistence))
}

hot_weeks_10 <- apply_to_raster_blocks(t2m_max_pct_10, detect_and_classify_hot_weeks, block_size = 10, context = dry_events_10, t = 95, n_cores = 5)

compute_hot_week_fraction <- function(d, h) {
  dry_events <- d$result
  hot_weeks  <- h$result

  no_events <- is.null(dry_events) ||
               (length(dry_events) == 1L && is.na(dry_events)) ||
               (is.numeric(dry_events) && length(dry_events) == 1L && dry_events == 0) ||
               (is.data.frame(dry_events) && nrow(dry_events) == 0L)

  if (no_events || is.null(hot_weeks)) return(NULL)

  n_events <- nrow(dry_events)
  fracs    <- numeric(n_events)

  for (e in seq_len(n_events)) {
    ds <- dry_events$start[e]
    dp <- dry_events$peak[e]
    if (is.na(ds) || is.na(dp)) {
      fracs[e] <- NA_real_
      next
    }
    window_len <- dp - ds + 1L
    n_hot      <- length(hot_weeks$onset[[e]]) + length(hot_weeks$persistence[[e]])
    fracs[e]   <- n_hot / window_len * 100
  }

  list(cell_id = d$cell_id, result = list(median = median(fracs, na.rm = TRUE), values = fracs))
}

hot_frac_10 <- Map(compute_hot_week_fraction, dry_events_10, hot_weeks_10)


detect_and_classify_hot_weeks <- function(temp, dry_events, t = 95) {

  # Return empty result if temperature series is all NA, or if detect_dry()
  # found no events (returned 0), found an empty data.frame, or returned NULL
  no_events <- is.null(dry_events) ||
               (length(dry_events) == 1L && is.na(dry_events)) ||
               (is.numeric(dry_events) && length(dry_events) == 1L && dry_events == 0) ||
               (is.data.frame(dry_events) && nrow(dry_events) == 0L)

  if (all(is.na(temp)) || no_events) {
    return(list(onset = list(), persistence = list()))
  }

  # Pre-allocate one slot per dry event for each category
  n_events    <- nrow(dry_events)
  onset       <- vector("list", n_events)
  persistence <- vector("list", n_events)

  for (e in seq_len(n_events)) {

    # Extract start and peak index of this dry event; skip if either is missing
    ds <- dry_events$start[e]
    dp <- dry_events$peak[e]
    if (is.na(ds) || is.na(dp)) next

    # Find indices of weeks within the onset window (dry start → dry peak)
    # where temperature exceeds the threshold; offset back to full-series indexing
    hot_idx <- which(temp[ds:dp] >= t) + ds - 1L
    if (length(hot_idx) == 0L) next

    # Weeks at index < 3 cannot have a valid 2-step lookback, so drop them
    hot_idx <- hot_idx[hot_idx >= 3L]
    if (length(hot_idx) == 0L) next

    # Retrieve temperature values for the one and two weeks prior to each hot week
    prev1 <- temp[hot_idx - 1L]
    prev2 <- temp[hot_idx - 2L]

    # Exclude hot weeks where either lookback value is missing (is.na catches NaN too)
    valid <- !is.na(prev1) & !is.na(prev2)

    # Persistence: heat was already present — at least one of the two preceding weeks >= t
    # Onset: heat newly arrived — both preceding weeks were below t
    persistence[[e]] <- hot_idx[valid & (prev1 >= t | prev2 >= t)]
    onset[[e]]       <- hot_idx[valid & (prev1 < t  & prev2 < t )]
  }

  return(list(onset = onset, persistence = persistence))
}

hot_weeks_10 <- apply_to_raster_blocks(t2m_max_pct_10, detect_and_classify_hot_weeks, block_size = 10, context = dry_events_10, t = 95, n_cores = 2)


# Per-cell week-to-week diff at hot-week onset/persistence indices.
diff_hmvar <- function(x, hot_weeks_result, week_type = "onset", fill_val = NA_real_) {

  if (is.null(hot_weeks_result)) return(NULL)   # cell not in hot_weeks -> drop

  n_time <- length(x)
  wks    <- unlist(hot_weeks_result[[week_type]])
  wks    <- wks[!is.na(wks) & wks >= 2L & wks <= n_time]

  if (length(wks) == 0L) {
    return(list(median = fill_val, diffs = fill_val))   # in hot_weeks but no indices for this type
  }

  diffs <- x[wks] - x[wks - 1L]

  if (all(is.na(diffs))) {
    list(median = fill_val, diffs = fill_val)
  } else {
    list(median = median(diffs, na.rm = TRUE), diffs = diffs)
  }
}

# Parallelized apply to raster function.
apply_to_raster_blocks <- function(raster, fun, block_size = 10, context = NULL, n_cores = 1, ...) {
  n_rows     <- nrow(raster)
  n_cols     <- ncol(raster)
  extra_args <- list(...)

  # If context is the output of apply_to_raster_blocks (a list of
  # list(cell_id=..., result=...) entries, possibly with NULL gaps), re-index
  # it by cell_id and unwrap result so context[[cell_id]] gives the value directly.
  if (!is.null(context) && length(context) > 0L) {
    non_null <- Filter(Negate(is.null), context)
    if (length(non_null) > 0L && is.list(non_null[[1L]]) && !is.null(non_null[[1L]]$cell_id)) {
      max_id     <- max(sapply(non_null, function(x) x$cell_id))
      ctx_lookup <- vector("list", max_id)
      for (item in non_null) ctx_lookup[[item$cell_id]] <- item$result
      context <- ctx_lookup
    }
  }

  row_starts <- seq(1, n_rows, by = block_size)
  n_blocks   <- length(row_starts)

  # Computation only -- receives a plain matrix, never touches the raster object
  process_block <- function(block) {
    block_results <- vector("list", nrow(block$v))
    for (j in seq_len(nrow(block$v))) {
      cell_id   <- block$cell_start + j - 1L
      call_args <- if (is.null(context)) {
        c(list(block$v[j, ]), extra_args)
      } else {
        c(list(block$v[j, ], context[[cell_id]]), extra_args)
      }
      result <- do.call(fun, call_args)

      if (!is.null(result) && !(inherits(result, "data.frame") && nrow(result) == 0L)) {
        block_results[[j]] <- list(cell_id = cell_id, result = result)
      }
    }
    block_results
  }

  all_results <- list()

  # Process n_cores blocks at a time: read sequentially, compute in parallel
  batch_starts <- seq(1, n_blocks, by = max(1L, n_cores))

  for (bi in seq_along(batch_starts)) {
    batch_idx <- seq(batch_starts[bi], min(batch_starts[bi] + n_cores - 1L, n_blocks))

    # Sequential I/O: read each block as a plain matrix in the parent process
    batch_blocks <- lapply(batch_idx, function(b) {
      start_row <- row_starts[b]
      end_row   <- min(start_row + block_size - 1L, n_rows)
      list(
        v          = terra::values(raster, row = start_row, nrows = end_row - start_row + 1L),
        start_row  = start_row,
        end_row    = end_row,
        cell_start = (start_row - 1L) * n_cols + 1L
      )
    })

    # Parallel compute: workers only see plain R matrices, no terra object
    batch_results <- if (n_cores > 1) {
      parallel::mclapply(batch_blocks, process_block, mc.cores = n_cores)
    } else {
      lapply(batch_blocks, process_block)
    }

    # Report progress and accumulate results
    for (k in seq_along(batch_idx)) {
      b <- batch_idx[k]
      cat("Processed rows", row_starts[b], "to",
          min(row_starts[b] + block_size - 1L, n_rows),
          sprintf("[batch %d/%d]\n", bi, length(batch_starts)))
    }

    all_results <- c(all_results, do.call(c, batch_results))
  }

  Filter(Negate(is.null), all_results)
}

# Turns apply_to_raster_blocks() output into an (nr x nc) spatial matrix.
create_matrix_from_list <- function(ex_list, nr, nc, extract = "median") {
  vals_matrix <- matrix(NA, nrow = nr, ncol = nc)

  cell_ids <- sapply(ex_list, function(x) if (!is.null(x)) x$cell_id else NA_integer_)
  extracted_values <- sapply(ex_list, function(x) if (!is.null(x)) x$result[[extract]] else NA_real_)

  valid <- !is.na(cell_ids)
  cell_ids <- cell_ids[valid]
  extracted_values <- extracted_values[valid]

  row_idx <- ((cell_ids - 1) %/% nc) + 1
  col_idx <- ((cell_ids - 1) %% nc) + 1
  vals_matrix[cbind(row_idx, col_idx)] <- extracted_values

  return(vals_matrix)
}

rdata_dir <- cdh$rdata_dir
flux_path <- file.path(cdh$weekly_dir, "fluxcom_H/sshf_20102019.nc")

fluxcom_dates       <- time(rast(flux_path))

nearest_fluxcom_idx <- sapply(time_idx, function(d) which.min(abs(as.numeric(d - fluxcom_dates))))
nc   <- nc_open(flux_path)
H_8d <- ncvar_get(nc, "H")                                   # [lon, lat, time]
nc_close(nc)
dim(H_8d) <- c(dim(H_8d)[1] * dim(H_8d)[2], dim(H_8d)[3])    # cells x 460, rows in terra cell order
H_wk <- H_8d[, nearest_fluxcom_idx] * 1e6 / 86400            # cells x 522, W m-2
rm(H_8d); invisible(gc())

# 2. Week-to-week change at every SoMo hot week, tagged with its event and weeks-before-peak offset
n_wk <- ncol(H_wk)
tag_cell <- function(cid) {
  peaks <- dry_events_10[[cid]]$result$peak
  hw    <- hot_weeks_10[[cid]]$result
  rbindlist(lapply(c("onset", "persistence"), function(type) {
    wk_list <- hw[[type]]
    wk <- unlist(wk_list)
    if (length(wk) == 0L) return(NULL)
    ev   <- rep(seq_along(wk_list), lengths(wk_list))
    keep <- !is.na(wk) & wk >= 2L & wk <= n_wk               # same filter as diff_hmvar()
    wk <- wk[keep]; ev <- ev[keep]
    if (length(wk) == 0L) return(NULL)
    data.table(cell_id = cid, event_idx = ev, category = type,
               offset = wk - peaks[ev],
               diff_value = H_wk[cid, wk] - H_wk[cid, wk - 1L])
  }))
}
cells_hot    <- which(vapply(hot_weeks_10, function(h) length(unlist(h$result)) > 0L, logical(1)))
offset_diffs <- rbindlist(lapply(cells_hot, tag_cell))[!is.na(diff_value)]

# 3. Barplot inputs
saveRDS(offset_diffs, file.path(rdata_dir, "offset_diffs_H_FluxCom.rds"))
save(dry_events_10, hot_weeks_10, file = file.path(rdata_dir, "somo_events_10.RData"))

# sanity check: median |change| should be ~3 W/m2 (~0.3 would mean still MJ)
offset_diffs[, .(rows = .N, cells = uniqueN(cell_id), median_abs = median(abs(diff_value))), by = category]



# Save as .nc file for plotting
nr <- nrow(H_rast_10)
nc <- ncol(H_rast_10)

# Extract extent and resolution
ext <- ext(H_rast_10)
res_x <- res(H_rast_10)[1]
res_y <- res(H_rast_10)[2]

# Create coordinate vectors
lons <- seq(ext$xmin + res_x/2, ext$xmax - res_x/2, length.out = nc)
lats <- seq(ext$ymax - res_y/2, ext$ymin + res_y/2, length.out = nr)
dim_lon <- ncdim_def("lon", "degrees_east", lons)
dim_lat <- ncdim_def("lat", "degrees_north", lats)

# Define variables for each decade
var_onset <- ncvar_def("diff_H_onset", "K per week", list(dim_lon, dim_lat),
                      missval = NA_real_, prec = "float")
var_persistence <- ncvar_def("diff_H_persistence", "K per week", list(dim_lon, dim_lat),
                            missval = NA_real_, prec = "float")

ncfile <- nc_create(file.path(cdh$plot_dir, "diff_FluxCom_H.nc"),
                     list(var_onset, var_persistence), force_v4 = FALSE)


diff_H_onset_mat <- create_matrix_from_list(diff_h_10_onset, nr, nc)
diff_H_persistence_mat <- create_matrix_from_list(diff_h_10_persistence, nr, nc)

# Write all variables
ncvar_put(ncfile, var_onset, t(diff_H_onset_mat))
ncvar_put(ncfile, var_persistence, t(diff_H_persistence_mat))

nc_close(ncfile)

save.image(file.path(cdh$rdata_dir, "hot_weeks_10_FluxCom_SoMo.RData"))
