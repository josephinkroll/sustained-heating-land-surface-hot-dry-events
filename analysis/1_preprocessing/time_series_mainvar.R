# =============================================================================
# Stage 1 - percentile series of soil moisture and maximum temperature (see analysis/how_to_run.md).
#
# Reads   weekly_ts/era5land_sm/wsmtot_19802019_masked.nc   total soil moisture, freeze-masked
#         weekly_ts/t2m_max/wt2m_max_19802019_masked.nc     weekly maximum 2 m temperature, freeze-masked
# Writes  the percentile of every week within the 1980-2019 record of its cell (compute_perc()), split by decade:
#           weekly_ts/era5land_sm/SM_pct_<dec>.nc, weekly_ts/t2m_max/t2m_max_pct_<dec>.nc   (<dec> = 80, 90, 00, 10)
#         the input of 2_event_detection/dryevents_hotweeks_detection.R.
# Long job: run in tmux.
# =============================================================================

# paths: analysis/paths.env (run from the repository root, or set CDH_ROOT)
source(file.path(Sys.getenv("CDH_ROOT", "."), "analysis", "cdh_config.R"))
source(file.path(cdh$code_dir, "cdh_functions.R"))   # shared helper functions
library(terra)

SMtot_rast <- rast(file.path(cdh$weekly_dir, "era5land_sm/wsmtot_19802019_masked.nc"))
time_idx <- time(SMtot_rast)

idx_80 <- as.Date(time_idx) >= as.Date("1980-01-01") & as.Date(time_idx) <= as.Date("1989-12-31")
idx_90 <- as.Date(time_idx) >= as.Date("1990-01-01") & as.Date(time_idx) <= as.Date("1999-12-31")
idx_00 <- as.Date(time_idx) >= as.Date("2000-01-01") & as.Date(time_idx) <= as.Date("2009-12-31")
idx_10 <- as.Date(time_idx) >= as.Date("2010-01-01") & as.Date(time_idx) <= as.Date("2019-12-31")

# ---- soil moisture ----------------------------------------------------------
SM_pct <- app(SMtot_rast, compute_perc)
names(SM_pct) <- time_idx

writeCDF(SM_pct[[which(idx_80)]], file.path(cdh$weekly_dir, "era5land_sm/SM_pct_80.nc"), overwrite=TRUE, compression=2)
writeCDF(SM_pct[[which(idx_90)]], file.path(cdh$weekly_dir, "era5land_sm/SM_pct_90.nc"), overwrite=TRUE, compression=2)
writeCDF(SM_pct[[which(idx_00)]], file.path(cdh$weekly_dir, "era5land_sm/SM_pct_00.nc"), overwrite=TRUE, compression=2)
writeCDF(SM_pct[[which(idx_10)]], file.path(cdh$weekly_dir, "era5land_sm/SM_pct_10.nc"), overwrite=TRUE, compression=2)
rm(SM_pct)

# ---- maximum 2 m temperature ------------------------------------------------
t2m_max_rast <- rast(file.path(cdh$weekly_dir, "t2m_max/wt2m_max_19802019_masked.nc"))  # 2088 layers, one per week
t2m_max_pct <- app(t2m_max_rast, compute_perc)
names(t2m_max_pct) <- time_idx

writeCDF(t2m_max_pct[[which(idx_80)]], file.path(cdh$weekly_dir, "t2m_max/t2m_max_pct_80.nc"), overwrite=TRUE, compression=2)
writeCDF(t2m_max_pct[[which(idx_90)]], file.path(cdh$weekly_dir, "t2m_max/t2m_max_pct_90.nc"), overwrite=TRUE, compression=2)
writeCDF(t2m_max_pct[[which(idx_00)]], file.path(cdh$weekly_dir, "t2m_max/t2m_max_pct_00.nc"), overwrite=TRUE, compression=2)
writeCDF(t2m_max_pct[[which(idx_10)]], file.path(cdh$weekly_dir, "t2m_max/t2m_max_pct_10.nc"), overwrite=TRUE, compression=2)
rm(t2m_max_pct)
