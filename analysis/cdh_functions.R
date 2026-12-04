# =============================================================================
# Helper functions shared by the analysis scripts. Every script that needs one of them sources this file
# right after cdh_config.R:
#   source(file.path(cdh$code_dir, "cdh_functions.R"))
#
# Cell ids: the functions that work per grid cell number the cells row-major, from the top-left corner
# (cell_id = (row - 1) * ncol + col), the same numbering terra uses.
# =============================================================================


# ---- general -------------------------------------------------------------------

# x if it is not NULL, otherwise y
`%||%` <- function(x, y) if (is.null(x)) y else x


# ---- weekly series -------------------------------------------------------------

# Percentile (0-100] of every week within the series of one cell (rank-based, ties get the highest rank).
# Cells with fewer than 50 % valid weeks are set to NA.
compute_perc <- function(x) {
  n <- sum(!is.na(x))                   # valid observations for this cell
  if (n == 0 || n < 0.5*length(x)) return(rep(NA_real_, length(x)))
  rank(x, ties.method = "max", na.last = "keep") / n * 100
}

# Writes the layers idx (logical) of raster r to path, unless path already exists.
save_subset <- function(r, idx, path) {
  if (!file.exists(path))
    writeCDF(r[[which(idx)]], path, overwrite = TRUE, compression = 2,
             chunksizes = c(ncol(r), nrow(r), 1))
}


# ---- block-wise processing of a raster -----------------------------------------

# Applies fun to the time series of every cell, reading the raster in blocks of block_size rows.
# Returns a list of list(cell_id, result) (cells with a NULL result are dropped). If context is such a
# list (e.g. the dry events), the matching entry is passed to fun as its second argument.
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

# Turns an apply_to_raster_blocks() result into a [row, col] matrix of result[[extract]] (NA elsewhere).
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


# ---- dry events and hot weeks --------------------------------------------------

# Dry events of one cell: returns a data.frame with the start, peak and end index of every event,
# 0 if the cell has no week at or below t, NA if the cell has no valid observation.
detect_dry <- function(x, t) {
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

    # Find the driest week (minimum SM value)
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

# Hot weeks of one cell: for every dry event, the indices of its onset and persistence weeks.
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

# For each dry event, counts hot weeks (onset + persistence) in the start-to-peak
# window and expresses them as a percentage of that window length.
# d: one element of a dry_events apply_to_raster_blocks output (list(cell_id, result))
# h: matching element of a hot_weeks apply_to_raster_blocks output
# Returns list(cell_id, result = list(median, values)), or NULL for cells with no events.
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


# ---- changes at hot weeks ------------------------------------------------------

# Week-to-week change x[week] - x[week - 1] at the hot weeks of one cell (week_type "onset" or
# "persistence"). Returns list(median, diffs); NULL if the cell has no hot-week entry, fill_val if it
# has no week of this type.
diff_hmvar <- function(x, hot_weeks_result, week_type = "onset", fill_val = NA_real_) {

  if (is.null(hot_weeks_result)) return(NULL)   # cell not in hot_weeks → drop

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
