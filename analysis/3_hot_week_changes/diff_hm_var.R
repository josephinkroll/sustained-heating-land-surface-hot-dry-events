# paths: analysis/paths.env (run from the repository root, or set CDH_ROOT)
source(file.path(Sys.getenv("CDH_ROOT", "."), "analysis", "cdh_config.R"))
library(terra)
library(ncdf4)

load(file.path(cdh$rdata_dir, "hot_weeks_80_90_00_10.RData"), verbose = T)
load(file.path(cdh$rdata_dir, "diff_hm_var.RData"), verbose = T)
#load(file.path(cdh$rdata_dir, "dry_peaks_80_90_00_10.RData"))

# SMtot_rast <- rast(file.path(cdh$weekly_dir, "era5land_sm/wsmtot_19802019_masked.nc"))
# time_idx <- time(SMtot_rast)


# idx_80 <- as.Date(time_idx) >= as.Date("1980-01-01") & as.Date(time_idx) <= as.Date("1989-12-31")
# idx_90 <- as.Date(time_idx) >= as.Date("1990-01-01") & as.Date(time_idx) <= as.Date("1999-12-31")
# idx_00 <- as.Date(time_idx) >= as.Date("2000-01-01") & as.Date(time_idx) <= as.Date("2009-12-31")
# idx_10 <- as.Date(time_idx) >= as.Date("2010-01-01") & as.Date(time_idx) <= as.Date("2019-12-31")



# h_rast_80 <- rast(file.path(cdh$weekly_dir, "gleam42a_H/sshf_80.nc"))
# h_rast_90 <- rast(file.path(cdh$weekly_dir, "gleam42a_H/sshf_90.nc"))
# h_rast_00 <- rast(file.path(cdh$weekly_dir, "gleam42a_H/sshf_00.nc"))
# h_rast_10 <- rast(file.path(cdh$weekly_dir, "gleam42a_H/sshf_10.nc"))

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

# diff_H_80_onset <- apply_to_raster_blocks(h_rast_80, diff_hmvar, block_size = 10, context = hot_weeks_80, week_type = "onset", n_cores = 4)
# diff_H_80_persistence <- apply_to_raster_blocks(h_rast_80, diff_hmvar, block_size = 10, context = hot_weeks_80, week_type = "persistence", n_cores = 4)


# diff_H_90_onset <- apply_to_raster_blocks(h_rast_90, diff_hmvar, block_size = 10, context = hot_weeks_90, week_type = "onset", n_cores = 4)
# diff_H_90_persistence <- apply_to_raster_blocks(h_rast_90, diff_hmvar, block_size = 10, context = hot_weeks_90, week_type = "persistence", n_cores = 4)


# diff_H_00_onset <- apply_to_raster_blocks(h_rast_00, diff_hmvar, block_size = 10, context = hot_weeks_00, week_type = "onset", n_cores = 4)
# diff_H_00_persistence <- apply_to_raster_blocks(h_rast_00, diff_hmvar, block_size = 10, context = hot_weeks_00, week_type = "persistence", n_cores = 4)


# diff_H_10_onset <- apply_to_raster_blocks(h_rast_10, diff_hmvar, block_size = 10, context = hot_weeks_10, week_type = "onset", n_cores = 4)
# diff_H_10_persistence <- apply_to_raster_blocks(h_rast_10, diff_hmvar, block_size = 10, context = hot_weeks_10, week_type = "persistence", n_cores = 4)


# save.image(file = file.path(cdh$rdata_dir, "diff_hm_var.RData"))



#Evaporative fraction
# ef_rast <- rast("Data/CDH/weekly_ts/gleam42a_ef/wgleam_ef_19802019.nc")

# ef_rast <- ef_rast[[1:2088]] #crop the desired length, processed to many years, but we only need 1980-2019

# idx_list <- list("80" = idx_80, "90" = idx_90, "00" = idx_00, "10" = idx_10)

# base <- cdh$weekly_dir

# save_subset <- function(r, idx, path) {
#   if (!file.exists(path))
#     writeCDF(r[[which(idx)]], path, overwrite = TRUE, compression = 2,
#              chunksizes = c(ncol(r), nrow(r), 1))
# }
# for (code in names(idx_list)) {
#   save_subset(ef_rast,  idx_list[[code]], file.path(base, sprintf("gleam42a_ef/w_ef_%s.nc", code)))
# }

# rm(ef_rast)

ef_rast_80 <- rast(file.path(cdh$weekly_dir, "gleam42a_ef/w_ef_80.nc"))
ef_rast_90 <- rast(file.path(cdh$weekly_dir, "gleam42a_ef/w_ef_90.nc"))
ef_rast_00 <- rast(file.path(cdh$weekly_dir, "gleam42a_ef/w_ef_00.nc"))
ef_rast_10 <- rast(file.path(cdh$weekly_dir, "gleam42a_ef/w_ef_10.nc"))


diff_EF_80_onset <- apply_to_raster_blocks(ef_rast_80, diff_hmvar, block_size = 10, context = hot_weeks_80, week_type = "onset", n_cores = 4)
diff_EF_80_persistence <- apply_to_raster_blocks(ef_rast_80, diff_hmvar, block_size = 10, context = hot_weeks_80, week_type = "persistence", n_cores = 4)

diff_EF_90_onset <- apply_to_raster_blocks(ef_rast_90, diff_hmvar, block_size = 10, context = hot_weeks_90, week_type = "onset", n_cores = 4)
diff_EF_90_persistence <- apply_to_raster_blocks(ef_rast_90, diff_hmvar, block_size = 10, context = hot_weeks_90, week_type = "persistence", n_cores = 4)

diff_EF_00_onset <- apply_to_raster_blocks(ef_rast_00, diff_hmvar, block_size = 10, context = hot_weeks_00, week_type = "onset", n_cores = 4)
diff_EF_00_persistence <- apply_to_raster_blocks(ef_rast_00, diff_hmvar, block_size = 10, context = hot_weeks_00, week_type = "persistence", n_cores = 4)

diff_EF_10_onset <- apply_to_raster_blocks(ef_rast_10, diff_hmvar, block_size = 10, context = hot_weeks_10, week_type = "onset", n_cores = 4)
diff_EF_10_persistence <- apply_to_raster_blocks(ef_rast_10, diff_hmvar, block_size = 10, context = hot_weeks_10, week_type = "persistence", n_cores = 4)

save.image(file = file.path(cdh$rdata_dir, "diff_hm_var.RData"))

#Net radiation
# snr_rast <- rast("Data/CDH/weekly_ts/net_rad/wnet_rad_19802019.nc")

# snr_rast <- snr_rast[[1:2088]] #crop the desired length, processed to many years, but we only need 1980-2019

# for (code in names(idx_list)) {
#   save_subset(snr_rast,  idx_list[[code]], file.path(base, sprintf("net_rad/w_snr_%s.nc", code)))
# }

# rm(snr_rast)

# snr_rast_80 <- rast(file.path(cdh$weekly_dir, "net_rad/w_snr_80.nc"))
# snr_rast_90 <- rast(file.path(cdh$weekly_dir, "net_rad/w_snr_90.nc"))
# snr_rast_00 <- rast(file.path(cdh$weekly_dir, "net_rad/w_snr_00.nc"))
# snr_rast_10 <- rast(file.path(cdh$weekly_dir, "net_rad/w_snr_10.nc"))


# diff_snr_80_onset <- apply_to_raster_blocks(snr_rast_80, diff_hmvar, block_size = 10, context = hot_weeks_80, week_type = "onset", n_cores = 4)
# diff_snr_80_persistence <- apply_to_raster_blocks(snr_rast_80, diff_hmvar, block_size = 10, context = hot_weeks_80, week_type = "persistence", n_cores = 4)

# diff_snr_90_onset <- apply_to_raster_blocks(snr_rast_90, diff_hmvar, block_size = 10, context = hot_weeks_90, week_type = "onset", n_cores = 4)
# diff_snr_90_persistence <- apply_to_raster_blocks(snr_rast_90, diff_hmvar, block_size = 10, context = hot_weeks_90, week_type = "persistence", n_cores = 4)

# diff_snr_00_onset <- apply_to_raster_blocks(snr_rast_00, diff_hmvar, block_size = 10, context = hot_weeks_00, week_type = "onset", n_cores = 4)
# diff_snr_00_persistence <- apply_to_raster_blocks(snr_rast_00, diff_hmvar, block_size = 10, context = hot_weeks_00, week_type = "persistence", n_cores = 4)

# diff_snr_10_onset <- apply_to_raster_blocks(snr_rast_10, diff_hmvar, block_size = 10, context = hot_weeks_10, week_type = "onset", n_cores = 4)
# diff_snr_10_persistence <- apply_to_raster_blocks(snr_rast_10, diff_hmvar, block_size = 10, context = hot_weeks_10, week_type = "persistence", n_cores = 4)

# save.image(file = file.path(cdh$rdata_dir, "diff_hm_var.RData"))


# Save as .nc file for plotting
nr <- nrow(ef_rast_80)
nc <- ncol(ef_rast_80)

# Extract extent and resolution
ext <- ext(ef_rast_80)
res_x <- res(ef_rast_80)[1]
res_y <- res(ef_rast_80)[2]

# Create coordinate vectors
lons <- seq(ext$xmin + res_x/2, ext$xmax - res_x/2, length.out = nc)
lats <- seq(ext$ymax - res_y/2, ext$ymin + res_y/2, length.out = nr)

# Helper function to create matrix from apply_to_raster_blocks output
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

# # Create matrices for each decade
# diff_snr_80_onset_mat <- create_matrix_from_list(diff_snr_80_onset, nr, nc)
# diff_snr_90_onset_mat <- create_matrix_from_list(diff_snr_90_onset, nr, nc)
# diff_snr_00_onset_mat <- create_matrix_from_list(diff_snr_00_onset, nr, nc)
# diff_snr_10_onset_mat <- create_matrix_from_list(diff_snr_10_onset, nr, nc)

# dim_lon <- ncdim_def("lon", "degrees_east", lons)
# dim_lat <- ncdim_def("lat", "degrees_north", lats)

# # Define variables for each decade
# var_80 <- ncvar_def("diff_snr_onset_80", "K per week", list(dim_lon, dim_lat),
#                      missval = NA_real_, prec = "float")

# var_90 <- ncvar_def("diff_snr_onset_90", "K per week", list(dim_lon, dim_lat),
#                      missval = NA_real_, prec = "float")

# var_00 <- ncvar_def("diff_snr_onset_00", "K per week", list(dim_lon, dim_lat),
#                      missval = NA_real_, prec = "float")

# var_10 <- ncvar_def("diff_snr_onset_10", "K per week", list(dim_lon, dim_lat),
#                      missval = NA_real_, prec = "float")


# # Create file with all variables
# ncfile <- nc_create(file.path(cdh$plot_dir, "diff_snr_onset.nc"),
#                     list(var_80, var_90, var_00, var_10), force_v4 = FALSE)

# # Write all variables
# ncvar_put(ncfile, var_80, t(diff_snr_80_onset_mat))
# ncvar_put(ncfile, var_90, t(diff_snr_90_onset_mat))
# ncvar_put(ncfile, var_00, t(diff_snr_00_onset_mat))
# ncvar_put(ncfile, var_10, t(diff_snr_10_onset_mat))

# nc_close(ncfile)


# # Create matrices for each decade
# diff_snr_80_persistence_mat <- create_matrix_from_list(diff_snr_80_persistence, nr, nc)
# diff_snr_90_persistence_mat <- create_matrix_from_list(diff_snr_90_persistence, nr, nc)
# diff_snr_00_persistence_mat <- create_matrix_from_list(diff_snr_00_persistence, nr, nc)
# diff_snr_10_persistence_mat <- create_matrix_from_list(diff_snr_10_persistence, nr, nc)


# # Define variables for each decade
# var_80 <- ncvar_def("diff_snr_persistence_80", "K per week", list(dim_lon, dim_lat),
#                      missval = NA_real_, prec = "float")

# var_90 <- ncvar_def("diff_snr_persistence _90", "K per week", list(dim_lon, dim_lat),
#                      missval = NA_real_, prec = "float")

# var_00 <- ncvar_def("diff_snr_persistence_00", "K per week", list(dim_lon, dim_lat),
#                      missval = NA_real_, prec = "float")

# var_10 <- ncvar_def("diff_snr_persistence_10", "K per week", list(dim_lon, dim_lat),
#                      missval = NA_real_, prec = "float")


# # Create file with all variables
# ncfile <- nc_create(file.path(cdh$plot_dir, "diff_snr_persistence.nc"),
#                     list(var_80, var_90, var_00, var_10), force_v4 = FALSE)

# # Write all variables
# ncvar_put(ncfile, var_80, t(diff_snr_80_persistence_mat))
# ncvar_put(ncfile, var_90, t(diff_snr_90_persistence_mat))
# ncvar_put(ncfile, var_00, t(diff_snr_00_persistence_mat))
# ncvar_put(ncfile, var_10, t(diff_snr_10_persistence_mat))

# nc_close(ncfile)

# #For sensibleheat flux
# diff_H_80_onset_mat <- create_matrix_from_list(diff_H_80_onset, nr, nc)
# diff_H_90_onset_mat <- create_matrix_from_list(diff_H_90_onset, nr, nc)
# diff_H_00_onset_mat <- create_matrix_from_list(diff_H_00_onset, nr, nc)
# diff_H_10_onset_mat <- create_matrix_from_list(diff_H_10_onset, nr, nc)


# # Define variables for each decade
# var_80 <- ncvar_def("diff_H_onset_80", "K per week", list(dim_lon, dim_lat),
#                      missval = NA_real_, prec = "float")

# var_90 <- ncvar_def("diff_H_onset _90", "K per week", list(dim_lon, dim_lat),
#                      missval = NA_real_, prec = "float")

# var_00 <- ncvar_def("diff_H_onset_00", "K per week", list(dim_lon, dim_lat),
#                      missval = NA_real_, prec = "float")

# var_10 <- ncvar_def("diff_H_onset_10", "K per week", list(dim_lon, dim_lat),
#                      missval = NA_real_, prec = "float")


# # Create file with all variables
# ncfile <- nc_create(file.path(cdh$plot_dir, "diff_H_onset.nc"),
#                     list(var_80, var_90, var_00, var_10), force_v4 = FALSE)

# # Write all variables
# ncvar_put(ncfile, var_80, t(diff_H_80_onset_mat))
# ncvar_put(ncfile, var_90, t(diff_H_90_onset_mat))
# ncvar_put(ncfile, var_00, t(diff_H_00_onset_mat))
# ncvar_put(ncfile, var_10, t(diff_H_10_onset_mat))

# nc_close(ncfile)


# # Create matrices for each decade
# diff_H_80_persistence_mat <- create_matrix_from_list(diff_H_80_persistence, nr, nc)
# diff_H_90_persistence_mat <- create_matrix_from_list(diff_H_90_persistence, nr, nc)
# diff_H_00_persistence_mat <- create_matrix_from_list(diff_H_00_persistence, nr, nc)
# diff_H_10_persistence_mat <- create_matrix_from_list(diff_H_10_persistence, nr, nc)


# # Define variables for each decade
# var_80 <- ncvar_def("diff_H_persistence_80", "K per week", list(dim_lon, dim_lat),
#                      missval = NA_real_, prec = "float")

# var_90 <- ncvar_def("diff_H_persistence _90", "K per week", list(dim_lon, dim_lat),
#                      missval = NA_real_, prec = "float")

# var_00 <- ncvar_def("diff_H_persistence_00", "K per week", list(dim_lon, dim_lat),
#                      missval = NA_real_, prec = "float")

# var_10 <- ncvar_def("diff_H_persistence_10", "K per week", list(dim_lon, dim_lat),
#                      missval = NA_real_, prec = "float")


# # Create file with all variables
# ncfile <- nc_create(file.path(cdh$plot_dir, "diff_H_persistence.nc"),
#                     list(var_80, var_90, var_00, var_10), force_v4 = FALSE)

# # Write all variables
# ncvar_put(ncfile, var_80, t(diff_H_80_persistence_mat))
# ncvar_put(ncfile, var_90, t(diff_H_90_persistence_mat))
# ncvar_put(ncfile, var_00, t(diff_H_00_persistence_mat))
# ncvar_put(ncfile, var_10, t(diff_H_10_persistence_mat))

# nc_close(ncfile)

# Evaporative fraction

diff_EF_80_onset_mat <- create_matrix_from_list(diff_EF_80_onset, nr, nc)
diff_EF_90_onset_mat <- create_matrix_from_list(diff_EF_90_onset, nr, nc)
diff_EF_00_onset_mat <- create_matrix_from_list(diff_EF_00_onset, nr, nc)
diff_EF_10_onset_mat <- create_matrix_from_list(diff_EF_10_onset, nr, nc)


# Define variables for each decade
var_80 <- ncvar_def("diff_EF_onset_80", "K per week", list(dim_lon, dim_lat),
                     missval = NA_real_, prec = "float")

var_90 <- ncvar_def("diff_EF_onset _90", "K per week", list(dim_lon, dim_lat),
                     missval = NA_real_, prec = "float")

var_00 <- ncvar_def("diff_EF_onset_00", "K per week", list(dim_lon, dim_lat),
                     missval = NA_real_, prec = "float")

var_10 <- ncvar_def("diff_EF_onset_10", "K per week", list(dim_lon, dim_lat),
                     missval = NA_real_, prec = "float")


# Create file with all variables
ncfile <- nc_create(file.path(cdh$plot_dir, "diff_EF_onset.nc"),
                    list(var_80, var_90, var_00, var_10), force_v4 = FALSE)

# Write all variables
ncvar_put(ncfile, var_80, t(diff_EF_80_onset_mat))
ncvar_put(ncfile, var_90, t(diff_EF_90_onset_mat))
ncvar_put(ncfile, var_00, t(diff_EF_00_onset_mat))
ncvar_put(ncfile, var_10, t(diff_EF_10_onset_mat))

nc_close(ncfile)

diff_EF_80_persistence_mat <- create_matrix_from_list(diff_EF_80_persistence, nr, nc)
diff_EF_90_persistence_mat <- create_matrix_from_list(diff_EF_90_persistence, nr, nc)
diff_EF_00_persistence_mat <- create_matrix_from_list(diff_EF_00_persistence, nr, nc)
diff_EF_10_persistence_mat <- create_matrix_from_list(diff_EF_10_persistence, nr, nc)


# Define variables for each decade
var_80 <- ncvar_def("diff_EF_persistence_80", "K per week", list(dim_lon, dim_lat),
                     missval = NA_real_, prec = "float")

var_90 <- ncvar_def("diff_EF_persistence _90", "K per week", list(dim_lon, dim_lat),
                     missval = NA_real_, prec = "float")

var_00 <- ncvar_def("diff_EF_persistence_00", "K per week", list(dim_lon, dim_lat),
                     missval = NA_real_, prec = "float")

var_10 <- ncvar_def("diff_EF_persistence_10", "K per week", list(dim_lon, dim_lat),
                     missval = NA_real_, prec = "float")


# Create file with all variables
ncfile <- nc_create(file.path(cdh$plot_dir, "diff_EF_persistence.nc"),
                    list(var_80, var_90, var_00, var_10), force_v4 = FALSE)

# Write all variables
ncvar_put(ncfile, var_80, t(diff_EF_80_persistence_mat))
ncvar_put(ncfile, var_90, t(diff_EF_90_persistence_mat))
ncvar_put(ncfile, var_00, t(diff_EF_00_persistence_mat))
ncvar_put(ncfile, var_10, t(diff_EF_10_persistence_mat))

nc_close(ncfile)

