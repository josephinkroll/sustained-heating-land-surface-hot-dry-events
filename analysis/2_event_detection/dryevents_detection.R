# =============================================================================
# Stage 2.1 - percentile series and dry events (see analysis/how_to_run.md).
#
# Reads   weekly_ts/era5land_sm/wsmtot_19802019_masked.nc   total soil moisture, freeze-masked
#         weekly_ts/t2m_max/wt2m_max_19802019_masked.nc     weekly maximum 2 m temperature, freeze-masked
# Writes  percentile series (rank of each week within the 1980-2019 record), split by decade:
#           weekly_ts/era5land_sm/SM_pct_<dec>.nc, weekly_ts/t2m_max/t2m_max_pct_<dec>.nc   (<dec> = 80, 90, 00, 10)
#         dry events of all four decades: every spell with a soil-moisture percentile <= 5 (peak = driest week;
#         the spell starts/ends where the percentile is >= 10):
#           Rdata/cDH/revisions/dry_peaks_80_90_00_10.RData   (objects dry_events_80, _90, _00, _10)
# Long job: run in tmux.
# =============================================================================

# paths: analysis/paths.env (run from the repository root, or set CDH_ROOT)
source(file.path(Sys.getenv("CDH_ROOT", "."), "analysis", "cdh_config.R"))
library(terra)
library(ncdf4)

compute_perc <- function(x) {
  n <- sum(!is.na(x))                   # valid observations for this cell
  if (n == 0 || n < 0.5*length(x)) return(rep(NA_real_, length(x)))
  rank(x, ties.method = "max", na.last = "keep") / n * 100
}
SMtot_rast <- rast(file.path(cdh$weekly_dir, "era5land_sm/wsmtot_19802019_masked.nc"))
time_idx <- time(SMtot_rast)
SM_pct <- app(SMtot_rast, compute_perc)
names(SM_pct) <- time_idx



idx_80 <- as.Date(time_idx) >= as.Date("1980-01-01") & as.Date(time_idx) <= as.Date("1989-12-31")
idx_90 <- as.Date(time_idx) >= as.Date("1990-01-01") & as.Date(time_idx) <= as.Date("1999-12-31")
idx_00 <- as.Date(time_idx) >= as.Date("2000-01-01") & as.Date(time_idx) <= as.Date("2009-12-31")
idx_10 <- as.Date(time_idx) >= as.Date("2010-01-01") & as.Date(time_idx) <= as.Date("2019-12-31")

writeCDF(SM_pct[[which(idx_80)]], file.path(cdh$weekly_dir, "era5land_sm/SM_pct_80.nc"), overwrite=TRUE, compression=2)

writeCDF(SM_pct[[which(idx_90)]], file.path(cdh$weekly_dir, "era5land_sm/SM_pct_90.nc"), overwrite=TRUE, compression=2)

writeCDF(SM_pct[[which(idx_00)]], file.path(cdh$weekly_dir, "era5land_sm/SM_pct_00.nc"), overwrite=TRUE, compression=2)

writeCDF(SM_pct[[which(idx_10)]], file.path(cdh$weekly_dir, "era5land_sm/SM_pct_10.nc"), overwrite=TRUE, compression=2)

SM_pct_80_rast <- rast(file.path(cdh$weekly_dir, "era5land_sm/SM_pct_80.nc"))
rm(SM_pct)

t2m_max_rast <- rast(file.path(cdh$weekly_dir, "t2m_max/wt2m_max_19802019_masked.nc"))  # 2088 layers, one per week
t2m_max_pct <- app(t2m_max_rast, compute_perc)
names(t2m_max_pct) <- time_idx

writeCDF(t2m_max_pct[[which(idx_80)]], file.path(cdh$weekly_dir, "t2m_max/t2m_max_pct_80.nc"), overwrite=TRUE, compression=2)
writeCDF(t2m_max_pct[[which(idx_90)]], file.path(cdh$weekly_dir, "t2m_max/t2m_max_pct_90.nc"), overwrite=TRUE, compression=2)
writeCDF(t2m_max_pct[[which(idx_00)]], file.path(cdh$weekly_dir, "t2m_max/t2m_max_pct_00.nc"), overwrite=TRUE, compression=2)
writeCDF(t2m_max_pct[[which(idx_10)]], file.path(cdh$weekly_dir, "t2m_max/t2m_max_pct_10.nc"), overwrite=TRUE, compression=2)

rm(t2m_max_pct)


SM_pct_80 <- rast(file.path(cdh$weekly_dir, "era5land_sm/SM_pct_80.nc"))
SM_pct_90 <- rast(file.path(cdh$weekly_dir, "era5land_sm/SM_pct_90.nc"))
SM_pct_00 <- rast(file.path(cdh$weekly_dir, "era5land_sm/SM_pct_00.nc"))
SM_pct_10 <- rast(file.path(cdh$weekly_dir, "era5land_sm/SM_pct_10.nc"))

#Detection of dry events - OPTIMIZED VERSION (returns start, peak, and end indices)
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

dry_events_80 <- apply_to_raster_blocks(SM_pct_80, detect_dry, block_size = 10, t = 5, n_cores = 2)
dry_events_90 <- apply_to_raster_blocks(SM_pct_90, detect_dry, block_size = 10, t = 5, n_cores = 2)
dry_events_00 <- apply_to_raster_blocks(SM_pct_00, detect_dry, block_size = 10, t = 5, n_cores = 2)
dry_events_10 <- apply_to_raster_blocks(SM_pct_10, detect_dry, block_size = 10, t = 5, n_cores = 2)

rm(SM_pct_90, SM_pct_00, SM_pct_10)



# detect_and_classify_hot_weeks <- function(temp, dry_events, t = 95) {

#   # Return empty result if temperature series is all NA, or if detect_dry()
#   # found no events (returned 0), found an empty data.frame, or returned NULL
#   no_events <- is.null(dry_events) ||
#                (length(dry_events) == 1L && is.na(dry_events)) ||
#                (is.numeric(dry_events) && length(dry_events) == 1L && dry_events == 0) ||
#                (is.data.frame(dry_events) && nrow(dry_events) == 0L)

#   if (all(is.na(temp)) || no_events) {
#     return(list(onset = list(), persistence = list()))
#   }

#   # Pre-allocate one slot per dry event for each category
#   n_events    <- nrow(dry_events)
#   onset       <- vector("list", n_events)
#   persistence <- vector("list", n_events)

#   for (e in seq_len(n_events)) {

#     # Extract start and peak index of this dry event; skip if either is missing
#     ds <- dry_events$start[e]
#     dp <- dry_events$peak[e]
#     if (is.na(ds) || is.na(dp)) next

#     # Find indices of weeks within the onset window (dry start → dry peak)
#     # where temperature exceeds the threshold; offset back to full-series indexing
#     hot_idx <- which(temp[ds:dp] >= t) + ds - 1L
#     if (length(hot_idx) == 0L) next

#     # Weeks at index < 3 cannot have a valid 2-step lookback, so drop them
#     hot_idx <- hot_idx[hot_idx >= 3L]
#     if (length(hot_idx) == 0L) next

#     # Retrieve temperature values for the one and two weeks prior to each hot week
#     prev1 <- temp[hot_idx - 1L]
#     prev2 <- temp[hot_idx - 2L]

#     # Exclude hot weeks where either lookback value is missing (is.na catches NaN too)
#     valid <- !is.na(prev1) & !is.na(prev2)

#     # Persistence: heat was already present — at least one of the two preceding weeks >= t
#     # Onset: heat newly arrived — both preceding weeks were below t
#     persistence[[e]] <- hot_idx[valid & (prev1 >= t | prev2 >= t)]
#     onset[[e]]       <- hot_idx[valid & (prev1 < t  & prev2 < t )]
#   }

#   return(list(onset = onset, persistence = persistence))
# }

# hot_weeks_80 <- apply_to_raster_blocks(t2m_max_pct_80, detect_and_classify_hot_weeks, block_size = 10, context = dry_events_80, t = 95, n_cores = 1)

# head(hot_weeks_80)

# # Step 1: find a cell_id that has actual dry events (non-zero data.frame)
# has_events <- which(sapply(dry_events_80, function(x) {
#   !is.null(x) && is.data.frame(x$result) && nrow(x$result) > 0
# }))

# test_id <- has_events[1]   # take the first one

# # Step 3: unwrap the dry events result
# test_dry <- dry_events_80[[test_id]]$result
# test_hot <- hot_weeks_80[[test_id]]$result
# test_diff_H <- diff_H_80_onset[[test_id]]$result

# dry_events_80[[test_id]]$cell_id
# hot_weeks_80[[test_id]]$cell_id


# The four event lists are what every later step loads (hot_weeks_tmux.R, hot_week_detection.R, stages 3-5).
save(dry_events_80, dry_events_90, dry_events_00, dry_events_10,
     file = file.path(cdh$rdata_dir, "dry_peaks_80_90_00_10.RData"))
