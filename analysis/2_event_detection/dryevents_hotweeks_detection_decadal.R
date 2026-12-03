# paths: analysis/paths.env (run from the repository root, or set CDH_ROOT)
source(file.path(Sys.getenv("CDH_ROOT", "."), "analysis", "cdh_config.R"))
library(terra)
library(ncdf4)

# =============================================================================
# Decadal-threshold variant of dryevents_detection.R + hot_week_detection.R.
#
# Those two scripts rank each week's soil-moisture / t2m_max value
# against the FULL 1980-2019 (40-year) distribution at each grid cell, then
# split the resulting percentile series by decade before detecting events
# (t = 5th percentile for dry events, t = 95th percentile for hot weeks).
#
# Here percentile ranks -- and therefore the detection thresholds -- are
# computed separately WITHIN each decade's own distribution, so e.g. the
# 5th-percentile dry threshold for the 1980s reflects only 1980s
# variability, not the full 40-year record. Detection logic itself
# (detect_dry, detect_and_classify_hot_weeks, compute_hot_week_fraction,
# the block-parallel apply, and the t = 5 / t = 95 threshold values) is the
# same as in those two scripts.
#
# Inputs are the raw (already decade-split, already masked) per-decade
# weekly time series that exist in the data folder alongside the 40-year
# files: w_smtot_{80,90,00,10}.nc and wt2m_max_{80,90,00,10}.nc (written by
# 1_preprocessing/split_weekly_by_decade.R). These were
# verified to be numerically identical (mod. float32 storage precision) to
# the corresponding slice of the 40-year masked files, so no extra masking
# step is needed here.
#
# Outputs mirror those of the two 40-year scripts but are written to *_decadal paths so
# nothing here overwrites the 40-year-threshold products. The dry_events_*
# / hot_weeks_* objects keep their original bare names inside their own
# *_decadal.RData files, so downstream scripts built around the 40-year
# version (e.g. dry_event_stats.R's compute_dry_event_stats(peaks_path=...))
# can be pointed at the decadal RData files with no other changes.
# =============================================================================

compute_perc <- function(x) {
  n <- sum(!is.na(x))                   # valid observations for this cell
  if (n == 0 || n < 0.5*length(x)) return(rep(NA_real_, length(x)))
  rank(x, ties.method = "max", na.last = "keep") / n * 100
}

# Detection of dry events (unchanged from dryevents_detection.R) - returns start, peak, end indices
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

# paralleized apply to raster function (unchanged from dryevents_detection.R / hot_week_detection.R)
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

# unchanged from hot_week_detection.R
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
# (unchanged from hot_week_detection.R)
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

base <- cdh$weekly_dir

# ----------------------------------------------------------------- #
# Per-decade percentile ranks, computed within each decade's own
# distribution (this is the only substantive difference from the
# 40-year-threshold originals).
# ----------------------------------------------------------------- #

# ---- 1980s ----
sm_pct_80_path  <- file.path(base, "era5land_sm/SM_pct_80_decadal.nc")
t2m_pct_80_path <- file.path(base, "t2m_max/t2m_max_pct_80_decadal.nc")

# Skip recomputing (and re-reading the raw file over CIFS) if an earlier run
# of this script already wrote the decadal percentile product.
if (!file.exists(sm_pct_80_path) || !file.exists(t2m_pct_80_path)) {
  SM_raw_80  <- rast(file.path(base, "era5land_sm/w_smtot_80.nc"))
  time_80    <- time(SM_raw_80)
  SM_pct_80  <- app(SM_raw_80, compute_perc)
  names(SM_pct_80) <- time_80
  writeCDF(SM_pct_80, sm_pct_80_path, overwrite = TRUE, compression = 2)
  rm(SM_raw_80, SM_pct_80)

  t2m_max_raw_80 <- rast(file.path(base, "t2m_max/wt2m_max_80.nc"))
  t2m_max_pct_80 <- app(t2m_max_raw_80, compute_perc)
  names(t2m_max_pct_80) <- time_80
  writeCDF(t2m_max_pct_80, t2m_pct_80_path, overwrite = TRUE, compression = 2)
  rm(t2m_max_raw_80, t2m_max_pct_80)
}

# ---- 1990s ----
sm_pct_90_path  <- file.path(base, "era5land_sm/SM_pct_90_decadal.nc")
t2m_pct_90_path <- file.path(base, "t2m_max/t2m_max_pct_90_decadal.nc")

if (!file.exists(sm_pct_90_path) || !file.exists(t2m_pct_90_path)) {
  SM_raw_90  <- rast(file.path(base, "era5land_sm/w_smtot_90.nc"))
  time_90    <- time(SM_raw_90)
  SM_pct_90  <- app(SM_raw_90, compute_perc)
  names(SM_pct_90) <- time_90
  writeCDF(SM_pct_90, sm_pct_90_path, overwrite = TRUE, compression = 2)
  rm(SM_raw_90, SM_pct_90)

  t2m_max_raw_90 <- rast(file.path(base, "t2m_max/wt2m_max_90.nc"))
  t2m_max_pct_90 <- app(t2m_max_raw_90, compute_perc)
  names(t2m_max_pct_90) <- time_90
  writeCDF(t2m_max_pct_90, t2m_pct_90_path, overwrite = TRUE, compression = 2)
  rm(t2m_max_raw_90, t2m_max_pct_90)
}

# ---- 2000s ----
sm_pct_00_path  <- file.path(base, "era5land_sm/SM_pct_00_decadal.nc")
t2m_pct_00_path <- file.path(base, "t2m_max/t2m_max_pct_00_decadal.nc")

if (!file.exists(sm_pct_00_path) || !file.exists(t2m_pct_00_path)) {
  SM_raw_00  <- rast(file.path(base, "era5land_sm/w_smtot_00.nc"))
  time_00    <- time(SM_raw_00)
  SM_pct_00  <- app(SM_raw_00, compute_perc)
  names(SM_pct_00) <- time_00
  writeCDF(SM_pct_00, sm_pct_00_path, overwrite = TRUE, compression = 2)
  rm(SM_raw_00, SM_pct_00)

  t2m_max_raw_00 <- rast(file.path(base, "t2m_max/wt2m_max_00.nc"))
  t2m_max_pct_00 <- app(t2m_max_raw_00, compute_perc)
  names(t2m_max_pct_00) <- time_00
  writeCDF(t2m_max_pct_00, t2m_pct_00_path, overwrite = TRUE, compression = 2)
  rm(t2m_max_raw_00, t2m_max_pct_00)
}

# ---- 2010s ----
sm_pct_10_path  <- file.path(base, "era5land_sm/SM_pct_10_decadal.nc")
t2m_pct_10_path <- file.path(base, "t2m_max/t2m_max_pct_10_decadal.nc")

if (!file.exists(sm_pct_10_path) || !file.exists(t2m_pct_10_path)) {
  SM_raw_10  <- rast(file.path(base, "era5land_sm/w_smtot_10.nc"))
  time_10    <- time(SM_raw_10)
  SM_pct_10  <- app(SM_raw_10, compute_perc)
  names(SM_pct_10) <- time_10
  writeCDF(SM_pct_10, sm_pct_10_path, overwrite = TRUE, compression = 2)
  rm(SM_raw_10, SM_pct_10)

  t2m_max_raw_10 <- rast(file.path(base, "t2m_max/wt2m_max_10.nc"))
  t2m_max_pct_10 <- app(t2m_max_raw_10, compute_perc)
  names(t2m_max_pct_10) <- time_10
  writeCDF(t2m_max_pct_10, t2m_pct_10_path, overwrite = TRUE, compression = 2)
  rm(t2m_max_raw_10, t2m_max_pct_10)
}

# Reload the decadal percentile products, materializing each fully into
# memory in a single pass. terra::values() on these deflated, time-chunked
# .nc files decompresses block-by-block when read in row-chunks the way
# apply_to_raster_blocks does -- that re-hits this CIFS mount ~70x per
# raster (~20s each, confirmed on SM_pct_80_decadal.nc: one 10-row block
# alone took as long as the whole 720-row file via ncvar_get). Reading the
# whole array once with ncvar_get and assigning it to the SpatRaster (same
# fix as fluxcom_SoMo_events.R, verified there against a direct terra read)
# means one read per file against the shared server instead of ~70, and
# apply_to_raster_blocks then slices every block from RAM.
load_pct_to_memory <- function(path) {
  r  <- rast(path)                       # grid / extent / crs / time
  nc <- nc_open(path)
  values(r) <- matrix(ncvar_get(nc, varnames(r)[1]), ncol = nlyr(r))
  nc_close(nc)
  r
}

SM_pct_80 <- load_pct_to_memory(sm_pct_80_path)
SM_pct_90 <- load_pct_to_memory(sm_pct_90_path)
SM_pct_00 <- load_pct_to_memory(sm_pct_00_path)
SM_pct_10 <- load_pct_to_memory(sm_pct_10_path)

t2m_max_pct_80 <- load_pct_to_memory(t2m_pct_80_path)
t2m_max_pct_90 <- load_pct_to_memory(t2m_pct_90_path)
t2m_max_pct_00 <- load_pct_to_memory(t2m_pct_00_path)
t2m_max_pct_10 <- load_pct_to_memory(t2m_pct_10_path)

# ----------------------------------------------------------------- #
# Dry event detection (t = 5th percentile of each decade's own distribution)
# ----------------------------------------------------------------- #
dry_events_80 <- apply_to_raster_blocks(SM_pct_80, detect_dry, block_size = 10, t = 5, n_cores = 2)
dry_events_90 <- apply_to_raster_blocks(SM_pct_90, detect_dry, block_size = 10, t = 5, n_cores = 2)
dry_events_00 <- apply_to_raster_blocks(SM_pct_00, detect_dry, block_size = 10, t = 5, n_cores = 2)
dry_events_10 <- apply_to_raster_blocks(SM_pct_10, detect_dry, block_size = 10, t = 5, n_cores = 2)

# Bare object names (dry_events_80 etc.) kept identical to the 40-year
# version's, so e.g. dry_event_stats.R::compute_dry_event_stats(peaks_path=...)
# can be pointed at this file directly.
save(dry_events_80, dry_events_90, dry_events_00, dry_events_10,
     file = file.path(cdh$rdata_dir, "dry_peaks_80_90_00_10_decadal.RData"))

rm(SM_pct_80, SM_pct_90, SM_pct_00, SM_pct_10)

# ----------------------------------------------------------------- #
# Hot week detection (t = 95th percentile of each decade's own distribution),
# classified into onset vs persistence within each decade's own dry events.
# ----------------------------------------------------------------- #
hot_weeks_80 <- apply_to_raster_blocks(t2m_max_pct_80, detect_and_classify_hot_weeks, block_size = 10, context = dry_events_80, t = 95, n_cores = 2)
hot_weeks_90 <- apply_to_raster_blocks(t2m_max_pct_90, detect_and_classify_hot_weeks, block_size = 10, context = dry_events_90, t = 95, n_cores = 2)
hot_weeks_00 <- apply_to_raster_blocks(t2m_max_pct_00, detect_and_classify_hot_weeks, block_size = 10, context = dry_events_00, t = 95, n_cores = 2)
hot_weeks_10 <- apply_to_raster_blocks(t2m_max_pct_10, detect_and_classify_hot_weeks, block_size = 10, context = dry_events_10, t = 95, n_cores = 2)

hot_frac_80 <- Map(compute_hot_week_fraction, dry_events_80, hot_weeks_80)
hot_frac_90 <- Map(compute_hot_week_fraction, dry_events_90, hot_weeks_90)
hot_frac_00 <- Map(compute_hot_week_fraction, dry_events_00, hot_weeks_00)
hot_frac_10 <- Map(compute_hot_week_fraction, dry_events_10, hot_weeks_10)

# ----------------------------------------------- #
###### Save as netcdf file to plot it in python #####
nr <- nrow(t2m_max_pct_80)
nc <- ncol(t2m_max_pct_80)

# Extract extent and resolution
ext_80 <- ext(t2m_max_pct_80)
res_x  <- res(t2m_max_pct_80)[1]
res_y  <- res(t2m_max_pct_80)[2]

# Create coordinate vectors
lons <- seq(ext_80$xmin + res_x/2, ext_80$xmax - res_x/2, length.out = nc)
lats <- seq(ext_80$ymax - res_y/2, ext_80$ymin + res_y/2, length.out = nr)

# Helper function to create matrix from hot_frac list
create_matrix_from_hot_frac <- function(hot_frac, nr, nc) {
  vals_matrix <- matrix(NA, nrow = nr, ncol = nc)

  cell_ids <- sapply(hot_frac, function(x) if (!is.null(x)) x$cell_id else NA_integer_)
  medians <- sapply(hot_frac, function(x) if (!is.null(x)) x$result$median else NA_real_)

  valid <- !is.na(cell_ids)
  cell_ids <- cell_ids[valid]
  medians <- medians[valid]

  row_idx <- ((cell_ids - 1) %/% nc) + 1
  col_idx <- ((cell_ids - 1) %% nc) + 1
  vals_matrix[cbind(row_idx, col_idx)] <- medians

  return(vals_matrix)
}

# Create matrices for each decade
mat_80 <- create_matrix_from_hot_frac(hot_frac_80, nr, nc)
mat_90 <- create_matrix_from_hot_frac(hot_frac_90, nr, nc)
mat_00 <- create_matrix_from_hot_frac(hot_frac_00, nr, nc)
mat_10 <- create_matrix_from_hot_frac(hot_frac_10, nr, nc)

dim_lon <- ncdim_def("lon", "degrees_east", lons)
dim_lat <- ncdim_def("lat", "degrees_north", lats)

# Define variables for each decade
var_80 <- ncvar_def("hot_week_frac_1980s", "percent", list(dim_lon, dim_lat),
                     missval = NA_real_, prec = "float")
var_90 <- ncvar_def("hot_week_frac_1990s", "percent", list(dim_lon, dim_lat),
                     missval = NA_real_, prec = "float")
var_00 <- ncvar_def("hot_week_frac_2000s", "percent", list(dim_lon, dim_lat),
                     missval = NA_real_, prec = "float")
var_10 <- ncvar_def("hot_week_frac_2010s", "percent", list(dim_lon, dim_lat),
                     missval = NA_real_, prec = "float")

# Create file with all variables
ncfile <- nc_create(file.path(cdh$plot_dir, "hot_week_frac_decadal.nc"),
                    list(var_80, var_90, var_00, var_10), force_v4 = FALSE)

# Write all variables
ncvar_put(ncfile, var_80, t(mat_80))
ncvar_put(ncfile, var_90, t(mat_90))
ncvar_put(ncfile, var_00, t(mat_00))
ncvar_put(ncfile, var_10, t(mat_10))

nc_close(ncfile)
# ----------------------------------------------- #

rm(t2m_max_pct_80, t2m_max_pct_90, t2m_max_pct_00, t2m_max_pct_10)

save.image(file.path(cdh$rdata_dir, "hot_weeks_80_90_00_10_decadal.RData"))
