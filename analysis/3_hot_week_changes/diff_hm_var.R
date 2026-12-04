# =============================================================================
# Stage 3 - week-to-week change of H, net radiation and EF at hot weeks (see analysis/how_to_run.md).
#
# For every decade and for onset and persistence weeks: per cell, the changes x[week] - x[week - 1] at the
# hot weeks (diff_hmvar() in analysis/cdh_functions.R) and their median.
#
# Reads   Rdata/cDH/revisions/dry_peaks_80_90_00_10.RData, hot_weeks_80_90_00_10.RData   (stage 2)
#         weekly_ts/gleam42a_H/sshf_<dec>.nc, net_rad/w_snr_<dec>.nc, gleam42a_ef/w_ef_<dec>.nc
#         (decade files from 1_preprocessing/split_weekly_by_decade.R)
# Writes  Rdata/cDH/revisions/diff_hm_var.RData
#           objects diff_<VAR>_<dec>_<phase> (per cell: list(median, diffs)); the file also holds the dry
#           events and hot weeks, which 5_grouped_analyses/weeks_prior_peak/dryness_offset_diffs.R reads
#         plotting_output/diff_{H,snr,EF}_{onset,persistence}.nc
#           variables diff_<VAR>_<phase>_<dec> (per-cell median; the units attribute "K per week" is a
#           leftover: H is in W m-2, EF unitless, net radiation in J m-2 day-1)
# Results that are already in diff_hm_var.RData are not computed again; delete the file to start over.
# Long job: run in tmux.
# =============================================================================

# paths: analysis/paths.env (run from the repository root, or set CDH_ROOT)
source(file.path(Sys.getenv("CDH_ROOT", "."), "analysis", "cdh_config.R"))
source(file.path(cdh$code_dir, "cdh_functions.R"))   # shared helper functions
library(terra)
library(ncdf4)

load(file.path(cdh$rdata_dir, "dry_peaks_80_90_00_10.RData"))
load(file.path(cdh$rdata_dir, "hot_weeks_80_90_00_10.RData"))

decades <- c("80", "90", "00", "10")
phases  <- c("onset", "persistence")
inputs  <- c(H   = "gleam42a_H/sshf_%s.nc",      # GLEAM sensible heat flux
             snr = "net_rad/w_snr_%s.nc",        # ERA5 net radiation
             EF  = "gleam42a_ef/w_ef_%s.nc")     # GLEAM evaporative fraction
result_pattern <- "^diff_(H|snr|EF)_[0-9]{2}_(onset|persistence)$"

# Results of an earlier run: take only the diff_* objects from the file (not any functions saved with them)
rdata_out <- file.path(cdh$rdata_dir, "diff_hm_var.RData")
if (file.exists(rdata_out)) {
  cache <- new.env()
  load(rdata_out, envir = cache)
  for (obj in grep(result_pattern, ls(cache), value = TRUE)) assign(obj, get(obj, envir = cache))
  rm(cache)
}


# ---- changes at the hot weeks, per cell -------------------------------------
for (v in names(inputs)) {
  for (dec in decades) {
    todo <- sprintf("diff_%s_%s_%s", v, dec, phases)
    todo <- todo[!vapply(todo, exists, logical(1), envir = globalenv(), inherits = FALSE)]
    if (length(todo) == 0) next
    r <- rast(file.path(cdh$weekly_dir, sprintf(inputs[[v]], dec)))
    for (obj in todo) {
      wt <- sub(".*_", "", obj)
      assign(obj, apply_to_raster_blocks(r, diff_hmvar, block_size = 10, context = get(paste0("hot_weeks_", dec)),
                                         week_type = wt, n_cores = 4))
    }
    save(list = c(grep(result_pattern, ls(), value = TRUE),
                  paste0("dry_events_", decades), paste0("hot_weeks_", decades)),
         file = rdata_out)
  }
}


# ---- per-cell medians as NetCDF, one file per variable and phase -------------
r_ref <- rast(file.path(cdh$weekly_dir, sprintf(inputs[["EF"]], "80")))
nr <- nrow(r_ref)
nc <- ncol(r_ref)
ext <- ext(r_ref)
res_x <- res(r_ref)[1]
res_y <- res(r_ref)[2]
lons <- seq(ext$xmin + res_x/2, ext$xmax - res_x/2, length.out = nc)
lats <- seq(ext$ymax - res_y/2, ext$ymin + res_y/2, length.out = nr)
dim_lon <- ncdim_def("lon", "degrees_east", lons)
dim_lat <- ncdim_def("lat", "degrees_north", lats)

for (v in names(inputs)) {
  for (wt in phases) {
    nc_vars <- lapply(decades, function(dec)
      ncvar_def(sprintf("diff_%s_%s_%s", v, wt, dec), "K per week", list(dim_lon, dim_lat),
                missval = NA_real_, prec = "float"))
    ncfile <- nc_create(file.path(cdh$plot_dir, sprintf("diff_%s_%s.nc", v, wt)), nc_vars, force_v4 = FALSE)
    for (k in seq_along(decades)) {
      mat <- create_matrix_from_list(get(sprintf("diff_%s_%s_%s", v, decades[k], wt)), nr, nc)
      ncvar_put(ncfile, nc_vars[[k]], t(mat))
    }
    nc_close(ncfile)
  }
}
