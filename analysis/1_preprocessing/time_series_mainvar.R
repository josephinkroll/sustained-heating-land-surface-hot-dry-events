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
idx_80 <- as.Date(time_idx) >= as.Date("1980-01-01") & as.Date(time_idx) <= as.Date("1989-12-31")
idx_90 <- as.Date(time_idx) >= as.Date("1990-01-01") & as.Date(time_idx) <= as.Date("1999-12-31")
idx_00 <- as.Date(time_idx) >= as.Date("2000-01-01") & as.Date(time_idx) <= as.Date("2009-12-31")
idx_10 <- as.Date(time_idx) >= as.Date("2010-01-01") & as.Date(time_idx) <= as.Date("2019-12-31")


snr_rast <- rast(file.path(cdh$weekly_dir, "net_rad/wnet_rad_19802019.nc"))
snr_rast <- snr_rast[[1:2088]]

H_rast <- rast(file.path(cdh$weekly_dir, "gleam42a_H/wgleam_H_19802019.nc"))
H_rast <- H_rast[[1:2088]]

EF_rast <- rast(file.path(cdh$weekly_dir, "gleam42a_ef/wgleam_ef_19802019.nc"))
EF_rast <- EF_rast[[1:2088]]

snr_pct <- app(snr_rast, compute_perc)
names(snr_pct) <- time_idx

H_pct <- app(H_rast, compute_perc)
names(H_pct) <- time_idx

EF_pct <- app(EF_rast, compute_perc)
names(EF_pct) <- time_idx

#save as .nc files
idx_list <- list("80" = idx_80, "90" = idx_90, "00" = idx_00, "10" = idx_10)

base <- cdh$weekly_dir

save_subset <- function(r, idx, path) {
  if (!file.exists(path))
    writeCDF(r[[which(idx)]], path, overwrite = TRUE, compression = 2,
             chunksizes = c(ncol(r), nrow(r), 1))
}

# for snr
for (code in names(idx_list)) {
  save_subset(snr_pct,  idx_list[[code]], file.path(base, sprintf("net_rad/snr_pct_%s.nc", code)))
}

# for H
for (code in names(idx_list)) {
  save_subset(H_pct,  idx_list[[code]], file.path(base, sprintf("gleam42a_H/H_pct_%s.nc", code)))
}

# for ef
for (code in names(idx_list)) {
  save_subset(EF_pct,  idx_list[[code]], file.path(base, sprintf("gleam42a_ef/ef_pct_%s.nc", code)))
}

rm(list=ls())