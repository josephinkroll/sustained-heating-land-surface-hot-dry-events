# =============================================================================
# Stage 2 - dry events, hot weeks and hot-week fraction (see analysis/how_to_run.md).
#
# Percentiles are ranked over the full 1980-2019 record (the version with percentiles ranked within each
# decade is dryevents_hotweeks_detection_decadal.R).
#
# Reads   percentile series from 1_preprocessing/time_series_mainvar.R:
#           weekly_ts/era5land_sm/SM_pct_<dec>.nc, weekly_ts/t2m_max/t2m_max_pct_<dec>.nc   (<dec> = 80, 90, 00, 10)
# Writes  1. dry events: every spell with a soil-moisture percentile <= 5 (peak = driest week; the spell
#            starts/ends where the percentile is >= 10):
#              Rdata/cDH/revisions/dry_peaks_80_90_00_10.RData   (objects dry_events_80, _90, _00, _10)
#         2. hot weeks: weeks between dry-event start and peak with a t2m_max percentile >= 95, classified as
#            onset (both preceding weeks < 95) or persistence (at least one preceding week >= 95):
#              Rdata/cDH/revisions/hot_weeks_80_90_00_10.RData   (objects hot_weeks_80, _90, _00, _10)
#         3. hot-week fraction: per cell, median over dry events of the share of hot weeks between dry start
#            and peak, in percent:
#              plotting_output/hot_week_frac.nc   (hot_week_frac_1980s, _1990s, _2000s, _2010s)
# The functions (detect_dry, detect_and_classify_hot_weeks, compute_hot_week_fraction, apply_to_raster_blocks)
# are in analysis/cdh_functions.R.
# Long job: run in tmux.
# =============================================================================

# paths: analysis/paths.env (run from the repository root, or set CDH_ROOT)
source(file.path(Sys.getenv("CDH_ROOT", "."), "analysis", "cdh_config.R"))
source(file.path(cdh$code_dir, "cdh_functions.R"))   # shared helper functions
library(terra)
library(ncdf4)


# ---- 1. dry events ----------------------------------------------------------

SM_pct_80 <- rast(file.path(cdh$weekly_dir, "era5land_sm/SM_pct_80.nc"))
SM_pct_90 <- rast(file.path(cdh$weekly_dir, "era5land_sm/SM_pct_90.nc"))
SM_pct_00 <- rast(file.path(cdh$weekly_dir, "era5land_sm/SM_pct_00.nc"))
SM_pct_10 <- rast(file.path(cdh$weekly_dir, "era5land_sm/SM_pct_10.nc"))

dry_events_80 <- apply_to_raster_blocks(SM_pct_80, detect_dry, block_size = 10, t = 5, n_cores = 2)
dry_events_90 <- apply_to_raster_blocks(SM_pct_90, detect_dry, block_size = 10, t = 5, n_cores = 2)
dry_events_00 <- apply_to_raster_blocks(SM_pct_00, detect_dry, block_size = 10, t = 5, n_cores = 2)
dry_events_10 <- apply_to_raster_blocks(SM_pct_10, detect_dry, block_size = 10, t = 5, n_cores = 2)
rm(SM_pct_80, SM_pct_90, SM_pct_00, SM_pct_10)

save(dry_events_80, dry_events_90, dry_events_00, dry_events_10,
     file = file.path(cdh$rdata_dir, "dry_peaks_80_90_00_10.RData"))


# ---- 2. hot weeks: onset and persistence ------------------------------------

t2m_max_pct_80 <- rast(file.path(cdh$weekly_dir, "t2m_max/t2m_max_pct_80.nc"))
t2m_max_pct_90 <- rast(file.path(cdh$weekly_dir, "t2m_max/t2m_max_pct_90.nc"))
t2m_max_pct_00 <- rast(file.path(cdh$weekly_dir, "t2m_max/t2m_max_pct_00.nc"))
t2m_max_pct_10 <- rast(file.path(cdh$weekly_dir, "t2m_max/t2m_max_pct_10.nc"))

hot_weeks_80 <- apply_to_raster_blocks(t2m_max_pct_80, detect_and_classify_hot_weeks, block_size = 10, context = dry_events_80, t = 95, n_cores = 2)
hot_weeks_90 <- apply_to_raster_blocks(t2m_max_pct_90, detect_and_classify_hot_weeks, block_size = 10, context = dry_events_90, t = 95, n_cores = 2)
hot_weeks_00 <- apply_to_raster_blocks(t2m_max_pct_00, detect_and_classify_hot_weeks, block_size = 10, context = dry_events_00, t = 95, n_cores = 2)
hot_weeks_10 <- apply_to_raster_blocks(t2m_max_pct_10, detect_and_classify_hot_weeks, block_size = 10, context = dry_events_10, t = 95, n_cores = 2)

save(hot_weeks_80, hot_weeks_90, hot_weeks_00, hot_weeks_10,
     file = file.path(cdh$rdata_dir, "hot_weeks_80_90_00_10.RData"))


# ---- 3. hot-week fraction ---------------------------------------------------

hot_frac_80 <- Map(compute_hot_week_fraction, dry_events_80, hot_weeks_80)
hot_frac_90 <- Map(compute_hot_week_fraction, dry_events_90, hot_weeks_90)
hot_frac_00 <- Map(compute_hot_week_fraction, dry_events_00, hot_weeks_00)
hot_frac_10 <- Map(compute_hot_week_fraction, dry_events_10, hot_weeks_10)

# Grid geometry for the NetCDF output
nr <- nrow(t2m_max_pct_80)
nc <- ncol(t2m_max_pct_80)
ext <- ext(t2m_max_pct_80)
res_x <- res(t2m_max_pct_80)[1]
res_y <- res(t2m_max_pct_80)[2]
lons <- seq(ext$xmin + res_x/2, ext$xmax - res_x/2, length.out = nc)
lats <- seq(ext$ymax - res_y/2, ext$ymin + res_y/2, length.out = nr)

# Per-cell median hot-week fraction as [lat, lon] matrices (NA where a cell has no dry event)
mat_80 <- create_matrix_from_list(hot_frac_80, nr, nc)
mat_90 <- create_matrix_from_list(hot_frac_90, nr, nc)
mat_00 <- create_matrix_from_list(hot_frac_00, nr, nc)
mat_10 <- create_matrix_from_list(hot_frac_10, nr, nc)

dim_lon <- ncdim_def("lon", "degrees_east", lons)
dim_lat <- ncdim_def("lat", "degrees_north", lats)

var_80 <- ncvar_def("hot_week_frac_1980s", "percent", list(dim_lon, dim_lat),
                     missval = NA_real_, prec = "float")
var_90 <- ncvar_def("hot_week_frac_1990s", "percent", list(dim_lon, dim_lat),
                     missval = NA_real_, prec = "float")
var_00 <- ncvar_def("hot_week_frac_2000s", "percent", list(dim_lon, dim_lat),
                     missval = NA_real_, prec = "float")
var_10 <- ncvar_def("hot_week_frac_2010s", "percent", list(dim_lon, dim_lat),
                     missval = NA_real_, prec = "float")

ncfile <- nc_create(file.path(cdh$plot_dir, "hot_week_frac.nc"),
                    list(var_80, var_90, var_00, var_10), force_v4 = FALSE)
ncvar_put(ncfile, var_80, t(mat_80))
ncvar_put(ncfile, var_90, t(mat_90))
ncvar_put(ncfile, var_00, t(mat_00))
ncvar_put(ncfile, var_10, t(mat_10))
nc_close(ncfile)
