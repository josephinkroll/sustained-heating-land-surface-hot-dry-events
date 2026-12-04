# ============================================================================
# diff_hm_var_suppl-fig.R
#
# Week-to-week change (x[week] - x[week-1]) at heat-wave ONSET and
# PERSISTENCE weeks, 2010s decade only, for the 6 supplementary-figure
# variables:
#   SM   - total soil moisture         (era5land_sm, m3 m-3)
#   t2m  - 2m max temperature          (t2m_max, K)
#   tcc  - total cloud cover           (era5_tcc, fraction 0-1)
#   ssrd - surface solar radiation down (ssrd, converted J m-2/day -> W m-2)
#   stru - surface thermal radiation up (stru, converted J m-2/day -> W m-2)
#   et   - evapotranspiration          (gleam42a_et, mm day-1)
#
# Structure: onset section first, persistence section second; within each,
# one variable at a time (diff_hmvar() via apply_to_raster_blocks()).
# Ends by writing exactly two multi-variable NetCDF files:
#   plotting_output/diff_hm_var_onset_2010s.nc
#   plotting_output/diff_hm_var_persistence_2010s.nc
#
# Radiation unit fix: ssrd/stru are raw ERA5 accumulated J m-2 (confirmed via
# cdo: units attr literally "J m**-2", magnitude ~1e7). Despite living in
# "weekly_ts" files, cross-checking the SAME timestep's raw mean across ssrd/
# stru/ssr (net radiation) against textbook global-mean surface radiation-
# budget figures (Trenberth/Kiehl-style, ~184 W/m2 for downward surface
# solar) showed these are DAILY-accumulated values sampled at weekly time
# resolution, not true 7-day sums: dividing by SEC_PER_WEEK (604800) gives
# ~27 W/m2 for ssrd (implausibly low), while SEC_PER_DAY (86400) gives ~186
# W/m2 (matches the textbook figure almost exactly). So conversion here uses
# SEC_PER_DAY, not SEC_PER_WEEK, at NetCDF-write time -- the cached diffs in
# the .RData stay in raw J m-2, only the final .nc output is in W m-2.
#
# Caching: if this script's own .RData already has a diff_* object (from a
# prior run), that computation is skipped; delete the .RData to start over.
# Long job: run in tmux.
# ============================================================================

# paths: analysis/paths.env (run from the repository root, or set CDH_ROOT)
source(file.path(Sys.getenv("CDH_ROOT", "."), "analysis", "cdh_config.R"))
source(file.path(cdh$code_dir, "cdh_functions.R"))   # shared helper functions
library(terra)
library(ncdf4)

# ---- config ----------------------------------------------------------------
base         <- cdh$weekly_dir
out_dir      <- cdh$plot_dir
rdata_out    <- file.path(cdh$rdata_dir, "diff_hm_var_suppl-fig.RData")
hotweeks_rd  <- file.path(cdh$rdata_dir, "hot_weeks_80_90_00_10.RData")
n_cores      <- 4
SEC_PER_DAY  <- 24 * 3600       # 86400: J m-2 accumulated over a day -> W m-2
                                 # (see header note: these "weekly_ts" radiation
                                 # files are daily-accumulated, not weekly-accumulated)

# ---- load hot-week indices (from this script's own cache if present) -------
# From the cache only the results and hot weeks are taken, not the functions and
# settings that an earlier run saved with them.
if (file.exists(rdata_out)) {
  cache <- new.env()
  load(rdata_out, envir = cache)
  for (obj in grep("^(diff_[A-Za-z]+_10_(onset|persistence)|hot_weeks_[0-9]{2})$", ls(cache), value = TRUE))
    assign(obj, get(obj, envir = cache))
  rm(cache)
}
if (!exists("hot_weeks_10")) load(hotweeks_rd, verbose = TRUE)

# ---- 2010s time-window mask -------------------------------------------------
# Reference: the era5land_sm master already spans exactly 1980-01-01..
# 2019-12-31 (2088 weekly steps); used only to build the 2010s subset for
# variables that don't have one on disk yet (currently just ET).
ref_time_idx <- time(rast(file.path(base, "era5land_sm/wsmtot_19802019_masked.nc")))
idx_10 <- as.Date(ref_time_idx) >= as.Date("2010-01-01") & as.Date(ref_time_idx) <= as.Date("2019-12-31")

# ---- helpers -----------------------------------------------------------------


# Writes one multi-variable NetCDF file from a list of
# list(name=, units=, longname=, data=, conversion=) specs.
write_diff_nc <- function(var_specs, out_path, nr, nc, lons, lats) {
  dim_lon <- ncdim_def("lon", "degrees_east", lons)
  dim_lat <- ncdim_def("lat", "degrees_north", lats)

  ncvars <- lapply(var_specs, function(v) {
    ncvar_def(v$name, v$units, list(dim_lon, dim_lat), missval = NA_real_,
              prec = "float", longname = v$longname)
  })

  ncfile <- nc_create(out_path, ncvars, force_v4 = FALSE)
  on.exit(nc_close(ncfile), add = TRUE)

  for (i in seq_along(var_specs)) {
    v   <- var_specs[[i]]
    mat <- create_matrix_from_list(v$data, nr, nc, extract = "median")
    if (!is.null(v$conversion)) mat <- mat / v$conversion
    ncvar_put(ncfile, ncvars[[i]], t(mat))
  }
}

# Checkpoint save, excluding SpatRaster objects: terra rasters embed a live
# C++ pointer that save()/load() cannot restore (a reloaded SpatRaster errors
# on first use, e.g. "external pointer is not valid" / "NULL value passed as
# symbol address"). They're also trivially cheap to reopen from their source
# .nc files (see above), so there's nothing to gain by caching them anyway --
# save.image() would otherwise keep re-embedding these broken objects into
# the .RData on every run.
save_state <- function(path) {
  keep <- Filter(function(n) !inherits(get(n, envir = .GlobalEnv), "SpatRaster"), ls(envir = .GlobalEnv))
  save(list = keep, file = path, envir = .GlobalEnv)
}

# ---- load/build the 2010s rasters (one per variable) ------------------------
# SM, t2m, tcc, ssrd, stru and ET have a 2010s subset on disk (made by
# 1_preprocessing/split_weekly_by_decade.R); the ET block below only cuts it
# (cropped to 1980-2019) if it is missing.

SMtot_rast_10 <- rast(file.path(base, "era5land_sm/w_smtot_10.nc"))
t2m_rast_10   <- rast(file.path(base, "t2m_max/wt2m_max_10.nc"))
tcc_rast_10   <- rast(file.path(base, "era5_tcc/w_tcc_10.nc"))
ssrd_rast_10  <- rast(file.path(base, "ssrd/w_ssrd_10.nc"))
stru_rast_10  <- rast(file.path(base, "stru/w_stru_10.nc"))

et_master  <- file.path(base, "gleam42a_et/wgleam_et_19802019.nc")
et_subset  <- file.path(base, "gleam42a_et/w_et_10.nc")
if (!file.exists(et_subset)) {
  ET_full <- rast(et_master)
  ET_full <- ET_full[[1:2088]]   # crop to 1980-2019; master extends to 2024
  save_subset(ET_full, idx_10, et_subset)
  rm(ET_full)
}
ET_rast_10 <- rast(et_subset)

# ==============================================================================
# ONSET
# ==============================================================================

if (!exists("diff_SM_10_onset"))
  diff_SM_10_onset <- apply_to_raster_blocks(SMtot_rast_10, diff_hmvar, block_size = 10,
                                              context = hot_weeks_10, week_type = "onset", n_cores = n_cores)

if (!exists("diff_t2m_10_onset"))
  diff_t2m_10_onset <- apply_to_raster_blocks(t2m_rast_10, diff_hmvar, block_size = 10,
                                               context = hot_weeks_10, week_type = "onset", n_cores = n_cores)

if (!exists("diff_tcc_10_onset"))
  diff_tcc_10_onset <- apply_to_raster_blocks(tcc_rast_10, diff_hmvar, block_size = 10,
                                               context = hot_weeks_10, week_type = "onset", n_cores = n_cores)

if (!exists("diff_ssrd_10_onset"))
  diff_ssrd_10_onset <- apply_to_raster_blocks(ssrd_rast_10, diff_hmvar, block_size = 10,
                                                context = hot_weeks_10, week_type = "onset", n_cores = n_cores)

if (!exists("diff_stru_10_onset"))
  diff_stru_10_onset <- apply_to_raster_blocks(stru_rast_10, diff_hmvar, block_size = 10,
                                                context = hot_weeks_10, week_type = "onset", n_cores = n_cores)

if (!exists("diff_et_10_onset"))
  diff_et_10_onset <- apply_to_raster_blocks(ET_rast_10, diff_hmvar, block_size = 10,
                                              context = hot_weeks_10, week_type = "onset", n_cores = n_cores)

save_state(rdata_out)

# ==============================================================================
# PERSISTENCE
# ==============================================================================

if (!exists("diff_SM_10_persistence"))
  diff_SM_10_persistence <- apply_to_raster_blocks(SMtot_rast_10, diff_hmvar, block_size = 10,
                                                    context = hot_weeks_10, week_type = "persistence", n_cores = n_cores)

if (!exists("diff_t2m_10_persistence"))
  diff_t2m_10_persistence <- apply_to_raster_blocks(t2m_rast_10, diff_hmvar, block_size = 10,
                                                     context = hot_weeks_10, week_type = "persistence", n_cores = n_cores)

if (!exists("diff_tcc_10_persistence"))
  diff_tcc_10_persistence <- apply_to_raster_blocks(tcc_rast_10, diff_hmvar, block_size = 10,
                                                     context = hot_weeks_10, week_type = "persistence", n_cores = n_cores)

if (!exists("diff_ssrd_10_persistence"))
  diff_ssrd_10_persistence <- apply_to_raster_blocks(ssrd_rast_10, diff_hmvar, block_size = 10,
                                                      context = hot_weeks_10, week_type = "persistence", n_cores = n_cores)

if (!exists("diff_stru_10_persistence"))
  diff_stru_10_persistence <- apply_to_raster_blocks(stru_rast_10, diff_hmvar, block_size = 10,
                                                      context = hot_weeks_10, week_type = "persistence", n_cores = n_cores)

if (!exists("diff_et_10_persistence"))
  diff_et_10_persistence <- apply_to_raster_blocks(ET_rast_10, diff_hmvar, block_size = 10,
                                                    context = hot_weeks_10, week_type = "persistence", n_cores = n_cores)

save_state(rdata_out)

# ==============================================================================
# Write final NetCDF output: one file for onset, one for persistence, each
# holding all 6 variables. Radiation variables (ssrd, stru) are divided by
# SEC_PER_DAY to convert daily-accumulated J m-2 -> W m-2.
# ==============================================================================

nr  <- nrow(SMtot_rast_10)
nc  <- ncol(SMtot_rast_10)
ext_r <- ext(SMtot_rast_10)
res_x <- res(SMtot_rast_10)[1]
res_y <- res(SMtot_rast_10)[2]

lons <- seq(ext_r$xmin + res_x / 2, ext_r$xmax - res_x / 2, length.out = nc)
lats <- seq(ext_r$ymax - res_y / 2, ext_r$ymin + res_y / 2, length.out = nr)

var_specs_onset <- list(
  list(name = "diff_SM",   units = "m3 m-3", longname = "Onset week-over-week change in total soil moisture (2010s)",       data = diff_SM_10_onset,   conversion = NULL),
  list(name = "diff_t2m",  units = "K",       longname = "Onset week-over-week change in 2m max temperature (2010s)",       data = diff_t2m_10_onset,  conversion = NULL),
  list(name = "diff_tcc",  units = "1",       longname = "Onset week-over-week change in total cloud cover (2010s)",        data = diff_tcc_10_onset,  conversion = NULL),
  list(name = "diff_ssrd", units = "W m-2",   longname = "Onset week-over-week change in surface solar radiation down (2010s)", data = diff_ssrd_10_onset, conversion = SEC_PER_DAY),
  list(name = "diff_stru", units = "W m-2",   longname = "Onset week-over-week change in surface thermal radiation up (2010s)", data = diff_stru_10_onset, conversion = SEC_PER_DAY),
  list(name = "diff_et",   units = "mm day-1", longname = "Onset week-over-week change in evapotranspiration (2010s)",      data = diff_et_10_onset,   conversion = NULL)
)

var_specs_persistence <- list(
  list(name = "diff_SM",   units = "m3 m-3", longname = "Persistence week-over-week change in total soil moisture (2010s)",       data = diff_SM_10_persistence,   conversion = NULL),
  list(name = "diff_t2m",  units = "K",       longname = "Persistence week-over-week change in 2m max temperature (2010s)",       data = diff_t2m_10_persistence,  conversion = NULL),
  list(name = "diff_tcc",  units = "1",       longname = "Persistence week-over-week change in total cloud cover (2010s)",        data = diff_tcc_10_persistence,  conversion = NULL),
  list(name = "diff_ssrd", units = "W m-2",   longname = "Persistence week-over-week change in surface solar radiation down (2010s)", data = diff_ssrd_10_persistence, conversion = SEC_PER_DAY),
  list(name = "diff_stru", units = "W m-2",   longname = "Persistence week-over-week change in surface thermal radiation up (2010s)", data = diff_stru_10_persistence, conversion = SEC_PER_DAY),
  list(name = "diff_et",   units = "mm day-1", longname = "Persistence week-over-week change in evapotranspiration (2010s)",      data = diff_et_10_persistence,   conversion = NULL)
)

write_diff_nc(var_specs_onset,       file.path(out_dir, "diff_hm_var_onset_2010s.nc"),       nr, nc, lons, lats)
write_diff_nc(var_specs_persistence, file.path(out_dir, "diff_hm_var_persistence_2010s.nc"), nr, nc, lons, lats)
