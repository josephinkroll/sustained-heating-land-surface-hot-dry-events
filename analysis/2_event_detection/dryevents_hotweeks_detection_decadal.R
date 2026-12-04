# paths: analysis/paths.env (run from the repository root, or set CDH_ROOT)
source(file.path(Sys.getenv("CDH_ROOT", "."), "analysis", "cdh_config.R"))
source(file.path(cdh$code_dir, "cdh_functions.R"))   # shared helper functions
library(terra)
library(ncdf4)

# =============================================================================
# Decadal-threshold variant of dryevents_hotweeks_detection.R.
#
# That script ranks each week's soil-moisture / t2m_max value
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
# same as in that script.
#
# Inputs are the raw (already decade-split, already masked) per-decade
# weekly time series that exist in the data folder alongside the 40-year
# files: w_smtot_{80,90,00,10}.nc and wt2m_max_{80,90,00,10}.nc (written by
# 1_preprocessing/split_weekly_by_decade.R). These were
# verified to be numerically identical (mod. float32 storage precision) to
# the corresponding slice of the 40-year masked files, so no extra masking
# step is needed here.
#
# Outputs mirror those of dryevents_hotweeks_detection.R but are written to *_decadal paths so
# nothing here overwrites the 40-year-threshold products. The dry_events_*
# / hot_weeks_* objects keep their original bare names inside their own
# *_decadal.RData files, so downstream scripts built around the 40-year
# version (e.g. dry_event_stats.R's compute_dry_event_stats(peaks_path=...))
# can be pointed at the decadal RData files with no other changes.
# Long job: run in tmux.
# =============================================================================


base <- cdh$weekly_dir

# ----------------------------------------------------------------- #
# Per-decade percentile ranks, computed within each decade's own
# distribution (this is the only substantive difference from the
# 40-year-threshold originals).
# ----------------------------------------------------------------- #

# ---- 1980s ----
sm_pct_80_path  <- file.path(base, "era5land_sm/SM_pct_80_decadal.nc")
t2m_pct_80_path <- file.path(base, "t2m_max/t2m_max_pct_80_decadal.nc")

# Skip recomputing if an earlier run of this script already wrote the decadal
# percentile product.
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

# Reload the decadal percentile products fully into memory in one pass
# (ncvar_get). Reading these compressed, time-chunked files block by block,
# as apply_to_raster_blocks would, decompresses the whole file again for every
# block; from memory every block is a cheap slice. Same approach as in
# fluxcom_SoMo_events.R.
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


# Create matrices for each decade
mat_80 <- create_matrix_from_list(hot_frac_80, nr, nc)
mat_90 <- create_matrix_from_list(hot_frac_90, nr, nc)
mat_00 <- create_matrix_from_list(hot_frac_00, nr, nc)
mat_10 <- create_matrix_from_list(hot_frac_10, nr, nc)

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
