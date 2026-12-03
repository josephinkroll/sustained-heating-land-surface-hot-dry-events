# Path configuration for the R scripts. Reads analysis/paths.env (the file to edit) and defines the
# list `cdh`; an environment variable of the same name as a key in paths.env overrides the file.
#
# Every R script starts with
#     source(file.path(Sys.getenv("CDH_ROOT", "."), "analysis", "cdh_config.R"))
# i.e. run the scripts from the repository root, or set CDH_ROOT to it. Sourcing this file again is harmless.
#
#   cdh$root          repository root                  cdh$code_dir    <root>/analysis (for source())
#   cdh$data_dir      processed data root              cdh$weekly_dir  <data_dir>/weekly_ts
#   cdh$daily_dir     <data_dir>/daily_ts              cdh$plot_dir    <data_dir>/plotting_output
#   cdh$dryness_file  <data_dir>/dryness_index/DI_19802019.nc
#   cdh$rdata_dir     intermediate .RData / .rds       cdh$fig_dir     figures and tables
#   cdh$raw_dir       raw products (cdo.sh only)       cdh$pft_file    ESA CCI 14-PFT file
#   cdh$grid_file     0.25 degree grid template        cdh$cdo_bin     cdo executable

cdh <- local({
  root <- normalizePath(Sys.getenv("CDH_ROOT", "."), mustWork = TRUE)
  code_dir <- file.path(root, "analysis")
  env_file <- file.path(code_dir, "paths.env")
  if (!file.exists(env_file))
    stop("Cannot find ", env_file, ". Run from the repository root or set CDH_ROOT to it.", call. = FALSE)

  # KEY=value lines; blank lines and lines starting with '#' are ignored
  lines <- trimws(readLines(env_file, warn = FALSE))
  lines <- lines[nzchar(lines) & !startsWith(lines, "#") & grepl("=", lines, fixed = TRUE)]
  cfg <- as.list(gsub("^[\"']|[\"']$", "", trimws(sub("^[^=]*=", "", lines))))
  names(cfg) <- trimws(sub("=.*$", "", lines))

  get <- function(key) {
    v <- Sys.getenv(key, "")
    if (nzchar(v)) return(v)
    if (is.null(cfg[[key]]) || !nzchar(cfg[[key]]))
      stop(key, " is not set in ", env_file, call. = FALSE)
    cfg[[key]]
  }

  data_dir <- get("CDH_DATA_DIR")
  list(
    root         = root,
    code_dir     = code_dir,
    data_dir     = data_dir,
    weekly_dir   = file.path(data_dir, "weekly_ts"),
    daily_dir    = file.path(data_dir, "daily_ts"),
    plot_dir     = file.path(data_dir, "plotting_output"),
    dryness_file = file.path(data_dir, "dryness_index", "DI_19802019.nc"),
    rdata_dir    = get("CDH_RDATA_DIR"),
    fig_dir      = get("CDH_FIG_DIR"),
    raw_dir      = get("CDH_RAW_DIR"),
    pft_file     = get("CDH_PFT_FILE"),
    grid_file    = get("CDH_GRID_FILE"),
    cdo_bin      = get("CDH_CDO_BIN")
  )
})
