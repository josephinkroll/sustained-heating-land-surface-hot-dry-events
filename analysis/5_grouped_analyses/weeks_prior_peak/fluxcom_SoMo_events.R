
# paths: analysis/paths.env (run from the repository root, or set CDH_ROOT)
source(file.path(Sys.getenv("CDH_ROOT", "."), "analysis", "cdh_config.R"))
source(file.path(cdh$code_dir, "cdh_functions.R"))   # shared helper functions
library(terra)
library(ncdf4)
library(data.table)

base         <- cdh$weekly_dir
ref_time_idx <- time(rast(file.path(base, "era5land_sm/wsmtot_19802019_masked.nc")))
idx_10 <- as.Date(ref_time_idx) >= as.Date("2010-01-01") & as.Date(ref_time_idx) <= as.Date("2019-12-31")

# ---- helpers -----------------------------------------------------------------
file.path(base, "t2m_mean/freeze_mask_filled_10.nc")
t2m_mask <- rast(file.path(base, "t2m_mean/freeze_mask_filled.nc"))
save_subset(t2m_mask, idx_10, file.path(base, "t2m_mean/freeze_mask_filled_10.nc"))

SMtot_rast <- rast(file.path(cdh$weekly_dir, "somo_sm/wsmtot_20102019_masked.nc"))
time_idx <- time(SMtot_rast)
SM_pct <- app(SMtot_rast, compute_perc)
names(SM_pct) <- time_idx

# Read the t2m percentile series straight into memory. Reading this compressed,
# time-chunked .nc block by block is slow; ncvar_get pulls the whole array in
# one pass and apply_to_raster_blocks then slices it from RAM. File lon is ascending and lat
# north-first, matching terra's cell order, so matrix(a, ncol = ntime) maps in
# without any flip (verified against a direct terra read: max abs diff 0).
t2m_pct_path   <- file.path(base, "t2m_max/t2m_max_pct_10.nc")
t2m_max_pct_10 <- rast(t2m_pct_path)                       # grid / extent / crs / time
nc <- nc_open(t2m_pct_path)
values(t2m_max_pct_10) <- matrix(ncvar_get(nc, "t2m_max_pct_10"),
                                 ncol = nlyr(t2m_max_pct_10))
nc_close(nc)

# t2m_max_pct_10's own 50%-valid-data gate was evaluated over the full
# 1980-2019 record (compute_perc() applied before subsetting to 2010s in
# dryevents_hotweeks_detection.R), while SM_pct's gate above is evaluated over the
# 2010s alone. Cells sitting near that 50% line can pass one window and fail
# the other -- almost entirely thawing-permafrost cells whose 2010s valid
# fraction exceeds their 40-year average. Rather than let SoMo register dry
# events at cells the temperature record doesn't cover, cap SoMo's domain to
# a subset of it: wherever t2m_max_pct_10 is NA for every week, null out
# SM_pct there too, so the 2010s-only analysis never covers more grid cells
# than the complete 40-year analysis already does.
t2m_allna <- app(t2m_max_pct_10, function(x) as.numeric(all(is.na(x))))
SM_pct    <- mask(SM_pct, t2m_allna, maskvalues = 1)


dry_events_10 <- apply_to_raster_blocks(SM_pct, detect_dry, block_size = 10, t = 5, n_cores = 5)


hot_weeks_10 <- apply_to_raster_blocks(t2m_max_pct_10, detect_and_classify_hot_weeks, block_size = 10, context = dry_events_10, t = 95, n_cores = 5)


hot_frac_10 <- Map(compute_hot_week_fraction, dry_events_10, hot_weeks_10)


hot_weeks_10 <- apply_to_raster_blocks(t2m_max_pct_10, detect_and_classify_hot_weeks, block_size = 10, context = dry_events_10, t = 95, n_cores = 2)


rdata_dir <- cdh$rdata_dir
flux_path <- file.path(cdh$weekly_dir, "fluxcom_H/sshf_20102019.nc")

fluxcom_dates       <- time(rast(flux_path))

nearest_fluxcom_idx <- sapply(time_idx, function(d) which.min(abs(as.numeric(d - fluxcom_dates))))
nc   <- nc_open(flux_path)
H_8d <- ncvar_get(nc, "H")                                   # [lon, lat, time]
nc_close(nc)
dim(H_8d) <- c(dim(H_8d)[1] * dim(H_8d)[2], dim(H_8d)[3])    # cells x 460, rows in terra cell order
H_wk <- H_8d[, nearest_fluxcom_idx] * 1e6 / 86400            # cells x 522, W m-2
rm(H_8d); invisible(gc())

# 2. Week-to-week change at every SoMo hot week, tagged with its event and weeks-before-peak offset
n_wk <- ncol(H_wk)
tag_cell <- function(cid) {
  peaks <- dry_events_10[[cid]]$result$peak
  hw    <- hot_weeks_10[[cid]]$result
  rbindlist(lapply(c("onset", "persistence"), function(type) {
    wk_list <- hw[[type]]
    wk <- unlist(wk_list)
    if (length(wk) == 0L) return(NULL)
    ev   <- rep(seq_along(wk_list), lengths(wk_list))
    keep <- !is.na(wk) & wk >= 2L & wk <= n_wk               # same filter as diff_hmvar()
    wk <- wk[keep]; ev <- ev[keep]
    if (length(wk) == 0L) return(NULL)
    data.table(cell_id = cid, event_idx = ev, category = type,
               offset = wk - peaks[ev],
               diff_value = H_wk[cid, wk] - H_wk[cid, wk - 1L])
  }))
}
cells_hot    <- which(vapply(hot_weeks_10, function(h) length(unlist(h$result)) > 0L, logical(1)))
offset_diffs <- rbindlist(lapply(cells_hot, tag_cell))[!is.na(diff_value)]

# 3. Barplot inputs
saveRDS(offset_diffs, file.path(rdata_dir, "offset_diffs_H_FluxCom.rds"))
save(dry_events_10, hot_weeks_10, file = file.path(rdata_dir, "somo_events_10.RData"))

# sanity check: median |change| should be ~3 W/m2 (~0.3 would mean still MJ)
offset_diffs[, .(rows = .N, cells = uniqueN(cell_id), median_abs = median(abs(diff_value))), by = category]


# Save as .nc file for plotting
nr <- nrow(H_rast_10)
nc <- ncol(H_rast_10)

# Extract extent and resolution
ext <- ext(H_rast_10)
res_x <- res(H_rast_10)[1]
res_y <- res(H_rast_10)[2]

# Create coordinate vectors
lons <- seq(ext$xmin + res_x/2, ext$xmax - res_x/2, length.out = nc)
lats <- seq(ext$ymax - res_y/2, ext$ymin + res_y/2, length.out = nr)
dim_lon <- ncdim_def("lon", "degrees_east", lons)
dim_lat <- ncdim_def("lat", "degrees_north", lats)

# Define variables for each decade
var_onset <- ncvar_def("diff_H_onset", "K per week", list(dim_lon, dim_lat),
                      missval = NA_real_, prec = "float")
var_persistence <- ncvar_def("diff_H_persistence", "K per week", list(dim_lon, dim_lat),
                            missval = NA_real_, prec = "float")

ncfile <- nc_create(file.path(cdh$plot_dir, "diff_FluxCom_H.nc"),
                     list(var_onset, var_persistence), force_v4 = FALSE)


diff_H_onset_mat <- create_matrix_from_list(diff_h_10_onset, nr, nc)
diff_H_persistence_mat <- create_matrix_from_list(diff_h_10_persistence, nr, nc)

# Write all variables
ncvar_put(ncfile, var_onset, t(diff_H_onset_mat))
ncvar_put(ncfile, var_persistence, t(diff_H_persistence_mat))

nc_close(ncfile)

save.image(file.path(cdh$rdata_dir, "hot_weeks_10_FluxCom_SoMo.RData"))
