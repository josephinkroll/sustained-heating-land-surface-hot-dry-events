# paths: analysis/paths.env (run from the repository root, or set CDH_ROOT)
source(file.path(Sys.getenv("CDH_ROOT", "."), "analysis", "cdh_config.R"))
library(terra)
library(ncdf4)

load(file.path(cdh$rdata_dir, "dry_peaks_80_90_00_10.RData"))

t2m_max_pct_80 <- rast(file.path(cdh$weekly_dir, "t2m_max/t2m_max_pct_80.nc"))
t2m_max_pct_90 <- rast(file.path(cdh$weekly_dir, "t2m_max/t2m_max_pct_90.nc"))
t2m_max_pct_00 <- rast(file.path(cdh$weekly_dir, "t2m_max/t2m_max_pct_00.nc"))
t2m_max_pct_10 <- rast(file.path(cdh$weekly_dir, "t2m_max/t2m_max_pct_10.nc"))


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

hot_weeks_80 <- apply_to_raster_blocks(t2m_max_pct_80, detect_and_classify_hot_weeks, block_size = 10, context = dry_events_80, t = 95, n_cores = 2)
hot_weeks_90 <- apply_to_raster_blocks(t2m_max_pct_90, detect_and_classify_hot_weeks, block_size = 10, context = dry_events_90, t = 95, n_cores = 2)
hot_weeks_00 <- apply_to_raster_blocks(t2m_max_pct_00, detect_and_classify_hot_weeks, block_size = 10, context = dry_events_00, t = 95, n_cores = 2)
hot_weeks_10 <- apply_to_raster_blocks(t2m_max_pct_10, detect_and_classify_hot_weeks, block_size = 10, context = dry_events_10, t = 95, n_cores = 2)

save.image(file.path(cdh$rdata_dir, "hot_weeks_80_90_00_10.RData"))