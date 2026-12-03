# paths: analysis/paths.env (run from the repository root, or set CDH_ROOT)
source(file.path(Sys.getenv("CDH_ROOT", "."), "analysis", "cdh_config.R"))
library(terra)
library(ncdf4)
library(parallel)

# ---------------------------------------------------------------------------
# H and advection contributions to hot-week temperature change, 2010s only.
#
# Steps:
#   - H contribution (abs weekly H, K/week)
#   - daily advection field (K/s)
#   - weekly mean of the daily advection (signed + |adv|), K/week
#   - hot-week advection contribution
#
# One tunable parameter:
#   blh            boundary layer height in m for the H term. Can be several
#                  values; one output file per value.
#
# The temperature gradient in the advection is the 3-point centred difference
# dT/dx = (T[i+1] - T[i-1]) / (2 * dx) (kernel weights -0.5, 0, 0.5).
#
# Usage (run in tmux; key=value arguments, all optional):
#   Rscript H_advection_contr_2010s.R blh=1000,1500,2000 run_adv=FALSE
#   Rscript H_advection_contr_2010s.R                      # defaults below
#
# Cost (measured 2026-09-26):
#   blh=1500 (H + advection): ~7 min, ~23 GB RAM peak when the existing
#     dadv_10_prefix.nc and wadv_10[_abs]_Kperweek.nc are present, so only the
#     hot-week extraction runs.
#   If the daily advection has to be computed: ~1 h, ~190 GB RAM peak, 4 cores,
#     plus ~15 GB (daily) + 2 x 2.2 GB (weekly) of new files in
#     daily_ts/advection/ (under CDH_DATA_DIR). The script stops before this step if less
#     than min_free_gb of RAM is available.
#   cdo prints an "HDF5-DIAG ... Not an HDF5 file" block for each weekly
#   averaging step; it is harmless (cdo still exits 0, results verified).
#
# Outputs (plotting_output/ under CDH_DATA_DIR, see analysis/paths.env):
#   abs_H_contr_10_blh<blh>.nc
#       H_contribution_10_onset, H_contribution_10_persistence
#   adv_contr_2010s_daily.nc                    (signed)
#       adv_contr_2010s_daily_onset, adv_contr_2010s_daily_persistence
#   adv_contr_2010s_daily_abs.nc                (mean |adv|)
#       adv_contr_2010s_daily_abs_onset, adv_contr_2010s_daily_abs_persistence
# ---------------------------------------------------------------------------


# ------------------------------------------------------------------------ #
# !!! --------------------------- Parameters --------------------------- !!! #
params <- list(
  blh            = 1500,     # m; vector allowed, e.g. c(1000, 1500, 2000)
  run_H          = TRUE,
  run_adv        = TRUE,
  adv_variants   = c("signed", "abs"),  # weekly mean of adv and/or of |adv|
  n_cores_H      = 2,        # apply_to_raster_blocks()
  n_cores_focal  = 4,        # focal() in the daily advection
  min_free_gb    = 220       # refuse to start a NEW daily advection run below this
                             # much available RAM (the run peaks at ~190 GB)
)

# Command-line overrides: key=value, vectors comma-separated
for (a in commandArgs(trailingOnly = TRUE)) {
  kv <- strsplit(a, "=", fixed = TRUE)[[1]]
  if (length(kv) != 2L || !kv[1] %in% names(params)) stop("Unknown argument: ", a)
  val <- strsplit(kv[2], ",", fixed = TRUE)[[1]]
  params[[kv[1]]] <- switch(class(params[[kv[1]]])[1],
                            numeric = as.numeric(val),
                            logical = as.logical(val),
                            val)
}
stopifnot(all(params$blh > 0),
          all(params$adv_variants %in% c("signed", "abs")))
str(params)

out_dir  <- cdh$plot_dir
cdo_bin  <- cdh$cdo_bin  # explicit path (CDH_CDO_BIN in paths.env): don't rely on PATH/env

seconds_per_week <- 7 * 24 * 3600  # 604800; K/s -> K/week
week_types       <- c("onset", "persistence")


# ------------------------------------------------------------------------ #
# !!! --------------- Load hot week and dry event indices -------------- !!! #
# Loaded into separate environments so only the 2010s objects are kept
# (both files also carry the other decades; hot_weeks_*.RData is a save.image).
e <- new.env()
load(file.path(cdh$rdata_dir, "hot_weeks_80_90_00_10.RData"), envir = e)
hot_weeks_10 <- e$hot_weeks_10
rm(e)

e <- new.env()
load(file.path(cdh$rdata_dir, "dry_peaks_80_90_00_10.RData"), envir = e)
dry_events_10 <- e$dry_events_10
rm(e); gc()

cat(sprintf("hot_weeks_10: %d cells, dry_events_10: %d cells\n",
            length(hot_weeks_10), length(dry_events_10)))

# Highest hot-week index (must be <= 523, the number of weekly layers)
max_hw_idx <- max(unlist(lapply(hot_weeks_10, function(x)
  unlist(x$result[week_types]))), na.rm = TRUE)
cat("Highest hot-week index:", max_hw_idx, "\n")


# ------------------------------------------------------------------------ #
# !!! ---------------------------- Helpers ------------------------------ !!! #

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

# Cell-centre coordinates of a raster
raster_coords <- function(r) {
  ext   <- ext(r)
  res_x <- res(r)[1]
  res_y <- res(r)[2]
  list(lons = seq(ext$xmin + res_x/2, ext$xmax - res_x/2, length.out = ncol(r)),
       lats = seq(ext$ymax - res_y/2, ext$ymin + res_y/2, length.out = nrow(r)))
}

# Write a named list of [lon x lat] matrices as float variables to one file
write_maps_nc <- function(path, mats, coords, atts = list()) {
  dim_lon <- ncdim_def("lon", "degrees_east", coords$lons)
  dim_lat <- ncdim_def("lat", "degrees_north", coords$lats)
  vars <- lapply(names(mats), function(v)
    ncvar_def(v, "K per week", list(dim_lon, dim_lat), missval = NA_real_, prec = "float"))
  ncfile <- nc_create(path, vars, force_v4 = FALSE)
  for (i in seq_along(vars)) ncvar_put(ncfile, vars[[i]], mats[[i]])
  for (a in names(atts)) ncatt_put(ncfile, 0, a, atts[[a]])
  nc_close(ncfile)
  cat("Saved:", path, "\n")
}

summarise_map <- function(label, m) {
  cat(sprintf("  %s: n valid cells: %d, mean: %.4f, range: [%.2f, %.2f] K/week\n",
              label, sum(!is.na(m)), mean(m, na.rm = TRUE),
              min(m, na.rm = TRUE), max(m, na.rm = TRUE)))
}


# ------------------------------------------------------------------------ #
# !!! ---------- Determine contribution of H to temperature ---------- !!! #
# Looped over params$blh and both week types; the grid is taken from
# sshf_10_abs.nc itself.

if (params$run_H) {

  roh_air <- 1.15 #density of air in kg/m3 (warm near-surface air; ~1.2 at 15 C)
  cp_air  <- 1005 #specific heat capacity of air in J/kg/K

  # to get temperature change per week we need to multiply with number of seconds per week (7*24*3600)
  # dT/dt = H/(roh_air * cp_air * blh) #temperature change per time step in K/s;H is in W/m2, roh_air in kg/m3, cp_air in J/kg/K, blh in m;

  # Weekly mean of |daily GLEAM H| (cdo.sh, "For Gleam H, 2010s only").
  # Values via ncdf4: terra reads of these files are slow.
  H_path      <- file.path(cdh$weekly_dir, "gleam42a_H/sshf_10_abs.nc")
  abs_sshf_10 <- rast(H_path)
  nc_H <- nc_open(H_path)
  values(abs_sshf_10) <- matrix(ncvar_get(nc_H, "H"),
                                ncol = nlyr(abs_sshf_10))
  nc_close(nc_H)
  stopifnot(nlyr(abs_sshf_10) >= max_hw_idx)

  compute_dT_dt_H <- function(sshf, hot_weeks_idx, week_type = "onset",
                               blh = 1500, roh_air = 1.15, cp_air = 1005) {
    # Handle cases where hot_weeks_idx might be NULL or no events
    if (is.null(hot_weeks_idx) ||
        (length(hot_weeks_idx) == 1L && is.na(hot_weeks_idx))) {
      return(list(mean = NA_real_, values = list()))
    }

    idx <- unlist(hot_weeks_idx[[week_type]])
    idx <- idx[which(!is.na(idx))] # Remove NA
    if (length(idx) == 0L) return(list(mean = NA_real_, values = list()))

    ind <- (sshf[idx] / (roh_air * cp_air * blh)) * 86400 * 7 # Convert to K per week
    return(list(mean = mean(ind, na.rm = TRUE), values = ind))
  }

  # Helper function to create matrix from apply_to_raster_blocks output
  create_matrix_from_list <- function(ex_list, nr, nc) {
    vals_matrix <- matrix(NA, nrow = nr, ncol = nc)

    cell_ids <- sapply(ex_list, function(x) if (!is.null(x)) x$cell_id else NA_integer_)
    means <- sapply(ex_list, function(x) if (!is.null(x)) x$result$mean else NA_real_)

    valid <- !is.na(cell_ids)
    cell_ids <- cell_ids[valid]
    means <- means[valid]

    row_idx <- ((cell_ids - 1) %/% nc) + 1
    col_idx <- ((cell_ids - 1) %% nc) + 1
    vals_matrix[cbind(row_idx, col_idx)] <- means

    return(vals_matrix)
  }

  nr <- nrow(abs_sshf_10)
  nc <- ncol(abs_sshf_10)
  coords_H <- raster_coords(abs_sshf_10)

  for (blh_i in params$blh) {
    cat(sprintf("\n========== H contribution, blh = %g m ==========\n", blh_i))
    H_mats <- list()
    for (wt in week_types) {
      cat(sprintf("Week type: %s\n", wt))
      dT_dt_abs_H_10 <- apply_to_raster_blocks(abs_sshf_10, compute_dT_dt_H,
                                               context = hot_weeks_10, week_type = wt,
                                               blh = blh_i, roh_air = roh_air, cp_air = cp_air,
                                               block_size = 10, n_cores = params$n_cores_H)
      # t(): [lat x lon] -> [lon x lat] for ncvar_put
      H_mats[[paste0("H_contribution_10_", wt)]] <- t(create_matrix_from_list(dT_dt_abs_H_10, nr, nc))
      summarise_map(wt, H_mats[[length(H_mats)]])
      rm(dT_dt_abs_H_10); gc()
    }
    write_maps_nc(file.path(out_dir, sprintf("abs_H_contr_10_blh%g.nc", blh_i)),
                  H_mats, coords_H,
                  atts = list(blh_m = blh_i, rho_air_kg_m3 = roh_air, cp_air_J_kg_K = cp_air,
                              H_input = H_path,
                              description = "mean over hot weeks of |H| / (rho * cp * blh) * 604800"))
  }

  rm(abs_sshf_10); gc()
}


# ------------------------------------------------------------------------ #
# !!! ------ Determine contribution of advection to temperature ------ !!! #
# 1. daily advection field, 2. weekly averaging with cdo, 3. hot-week
# extraction.

if (params$run_adv) {

  # The existing dadv_10_prefix.nc / wadv_10[_abs]_Kperweek.nc are reused, not recomputed.

  # Run a cdo command into a .tmp file and rename only on success: the steps
  # below are skipped when their output exists, so a half-written file from
  # a crashed run must never sit under the final name.
  run_cdo <- function(args, out_path) {
    tmp_path <- paste0(out_path, ".tmp")
    status <- system(sprintf("%s %s %s", shQuote(cdo_bin), args, shQuote(tmp_path)))
    if (status != 0) {
      unlink(tmp_path)
      stop("cdo failed with status ", status, ": ", args)
    }
    file.rename(tmp_path, out_path)
  }

  base_daily <- cdh$daily_dir
  t2m_path   <- file.path(base_daily, "t2m_mean/dt2m_mean_10_prefix.nc")
  u_path     <- file.path(base_daily, "wind_u/du10_10_prefix.nc")
  v_path     <- file.path(base_daily, "wind_v/dv10_10_prefix.nc")
  dadv_path  <- file.path(base_daily, "advection/dadv_10_prefix.nc")
  wadv_paths <- c(
    signed = file.path(base_daily, "advection/wadv_10_Kperweek.nc"),
    abs    = file.path(base_daily, "advection/wadv_10_abs_Kperweek.nc")
  )[params$adv_variants]

  # --- 1. Daily advection field (raw K/s) ---------------------------------
  if (file.exists(dadv_path)) {
    cat("Daily advection already exists, reusing:", dadv_path, "\n")
  } else if (all(file.exists(wadv_paths))) {
    cat("Weekly advection already exists, skipping the daily step\n")
  } else {

    stopifnot(file.exists(t2m_path), file.exists(u_path), file.exists(v_path))

    # Server is shared (503 GB): don't start if the ~190 GB peak would not fit
    mem_avail_gb <- as.numeric(sub("\\D*(\\d+).*", "\\1",
                                   grep("^MemAvailable", readLines("/proc/meminfo"), value = TRUE))) / 1024^2
    cat(sprintf("Available RAM: %.0f GB (need >= %g GB)\n", mem_avail_gb, params$min_free_gb))
    if (mem_avail_gb < params$min_free_gb)
      stop(sprintf("Only %.0f GB RAM available; the daily advection peaks at ~190 GB. ",
                   mem_avail_gb),
           "Try again later (or lower min_free_gb= if you are sure).")

    # /tmp is the shared ROOT filesystem (437 GB, all users).
    terra_tmp <- "/tmp/terra_jk1375_daily10"
    dir.create(terra_tmp, showWarnings = FALSE)
    terraOptions(tempdir = terra_tmp, memfrac = 0.75, progress = 10)

    to_memory <- function(r) setValues(r, values(r))

    focal_parallel <- function(r, w, n_cores, tag) {
      n      <- nlyr(r)
      chunks <- split(seq_len(n), ceiling(seq_len(n) / ceiling(n / n_cores)))
      paths  <- mclapply(seq_along(chunks), function(k) {
        out <- file.path(terra_tmp, sprintf("%s_chunk%02d.tif", tag, k))
        writeRaster(focal(r[[chunks[[k]]]], w = w, fun = "sum", na.policy = "all"),
                    out, overwrite = TRUE)
        out
      }, mc.cores = n_cores)
      if (!all(vapply(paths, is.character, logical(1))))
        stop("focal_parallel: a worker failed for tag ", tag)
      rast(unlist(paths))
    }

    # Delete a tag's on-disk .tif chunks right after they've been read into memory
    cleanup_tag_chunks <- function(tag) {
      f <- list.files(terra_tmp, pattern = paste0("^", tag, "_chunk"), full.names = TRUE)
      if (length(f)) file.remove(f)
    }

    # Centred-difference kernels, per GRID STEP:
    #   sum(w * T) = (T[i+1] - T[i-1]) / 2
    # Dividing by the one-step spacing (dx_m, dy_m below) then gives K/m.
    # Rows run north to south, hence the flipped sign for y (positive = warmer
    # to the north).
    w_x <- matrix(c(-0.5, 0, 0.5), nrow = 1, ncol = 3)
    w_y <- matrix(c( 0.5, 0, -0.5), nrow = 3, ncol = 1)

    cat("Loading daily rasters (t2m_mean, u10, v10) into memory...\n")
    t2m <- to_memory(rast(t2m_path))
    u   <- to_memory(rast(u_path))
    v   <- to_memory(rast(v_path))
    cat(sprintf("  nlyr = %d (expect 3655 = 522 full weeks x 7 days + 1 trailing partial-week day)\n", nlyr(t2m)))
    # 3655: hot_weeks_10 indexes a 523rd trailing partial week (2019-12-31 only).
    stopifnot(nlyr(t2m) == 3655, nlyr(u) == 3655, nlyr(v) == 3655)

    nc_cells <- ncol(t2m)
    nr       <- nrow(t2m)

    tag_x <- "dTdx_10d"
    tag_y <- "dTdy_10d"

    cat("Computing daily temperature gradients (parallel focal)...\n")
    dTdx_num <- to_memory(focal_parallel(t2m, w_x, params$n_cores_focal, tag_x))
    cleanup_tag_chunks(tag_x)
    cat("  dTdx done\n")
    dTdy_num <- to_memory(focal_parallel(t2m, w_y, params$n_cores_focal, tag_y))
    cleanup_tag_chunks(tag_y)
    cat("  dTdy done\n")

    rm(t2m); gc()

    cat("Converting to physical gradients (K/m)...\n")
    m_per_deg <- 111195
    dy_m  <- m_per_deg * yres(dTdx_num)
    lat_r <- init(dTdx_num[[1]], "y")
    dx_m  <- m_per_deg * cos(lat_r * pi / 180) * xres(dTdx_num)
    dTdx  <- dTdx_num / dx_m
    dTdy  <- dTdy_num / dy_m
    rm(dTdx_num, dTdy_num); gc()

    cat("Computing daily advection field (raw K/s, no time-scaling yet)...\n")
    adv <- -(u * dTdx + v * dTdy)
    rm(u, v, dTdx, dTdy); gc()

    # Chunked write: ncdf4 cannot write > 2^31-1 elements in one call
    cat("Saving daily advection (chunked to avoid ncdf4 long-vector limit)...\n")
    chunk_size  <- 900
    n           <- nlyr(adv)
    starts      <- seq(1, n, by = chunk_size)
    chunk_paths <- character(length(starts))
    for (i in seq_along(starts)) {
      lo <- starts[i]
      hi <- min(lo + chunk_size - 1, n)
      chunk_path <- sprintf("%s_part%02d.nc", tools::file_path_sans_ext(dadv_path), i)
      writeCDF(adv[[lo:hi]], chunk_path, overwrite = TRUE, varname = "adv_daily",
               longname = "horizontal temperature advection, daily, raw K/s",
               unit = "K s-1", compression = 2, chunksizes = c(nc_cells, nr, 1))
      chunk_paths[i] <- chunk_path
      cat(sprintf("  wrote layers %d-%d -> %s\n", lo, hi, chunk_path))
    }
    rm(adv); gc()

    cat("Merging chunks via cdo mergetime...\n")
    run_cdo(sprintf("-s mergetime %s", paste(shQuote(chunk_paths), collapse = " ")), dadv_path)
    file.remove(chunk_paths)

    cat("Cleaning up terra temp tiles...\n")
    unlink(list.files(terra_tmp, pattern = "\\.tif$", full.names = TRUE))
    tmpFiles(remove = TRUE)
    gc()
    cat("Daily advection written to:", dadv_path, "\n")
  }

  # --- 2. Weekly mean, then K/s -> K/week (cdo.sh) -------------------------
  # Averaging first keeps the eddy term; mulc is a linear rescale afterwards.
  # Same as cdo.sh's two steps (timselmean,7 then mulc,604800), just chained
  # without the intermediate _Ks file. "abs": -abs on each DAILY field before
  # the weekly mean, i.e. mean(|adv|).
  for (variant in names(wadv_paths)) {
    if (file.exists(wadv_paths[[variant]])) {
      cat("Weekly advection already exists, reusing:", wadv_paths[[variant]], "\n")
      next
    }
    cat(sprintf("Weekly mean advection (%s) via cdo...\n", variant))
    run_cdo(sprintf("-s mulc,%d -timselmean,7 %s%s", seconds_per_week,
                    if (variant == "abs") "-abs " else "", shQuote(dadv_path)),
            wadv_paths[[variant]])
  }

  # --- 3. Hot-week extraction ----------------------------------------------
  compute_adv_means <- function(adv, hot_weeks, week_type, n_cells) {
    av    <- values(adv)               # [n_cells x nlyr]; a cell's series is a ROW
    means <- rep(NA_real_, n_cells)
    for (item in hot_weeks) {
      if (is.null(item)) next
      idx <- unlist(item$result[[week_type]])
      idx <- idx[!is.na(idx)]
      if (length(idx) == 0L) next
      means[item$cell_id] <- mean(av[item$cell_id, idx], na.rm = TRUE)
    }
    means
  }

  for (variant in names(wadv_paths)) {
    cat(sprintf("\n========== Advection contribution (%s) ==========\n", variant))
    wadv <- rast(wadv_paths[[variant]])
    n_cells  <- ncell(wadv)
    nr       <- nrow(wadv)
    nc_cells <- ncol(wadv)
    cat(sprintf("Loaded weekly advection: nlyr=%d (expect 523), ncell=%d\n", nlyr(wadv), n_cells))
    stopifnot(nlyr(wadv) == 523)

    var_stub <- if (variant == "abs") "adv_contr_2010s_daily_abs" else "adv_contr_2010s_daily"
    adv_mats <- list()
    for (wt in week_types) {
      cat(sprintf("Extracting hot-week contributions (%s)...\n", wt))
      means <- compute_adv_means(wadv, hot_weeks_10, wt, n_cells)
      adv_mats[[paste0(var_stub, "_", wt)]] <- matrix(means, nrow = nc_cells, ncol = nr)  # [lon x lat]
      summarise_map(wt, means)
    }
    write_maps_nc(file.path(out_dir, paste0(var_stub, ".nc")),
                  adv_mats, raster_coords(wadv),
                  atts = list(adv_input = wadv_paths[[variant]]))
    rm(wadv, adv_mats); gc()
  }
}

cat("\nDone.\n")
