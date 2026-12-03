# paths: analysis/paths.env (run from the repository root, or set CDH_ROOT)
source(file.path(Sys.getenv("CDH_ROOT", "."), "analysis", "cdh_config.R"))
library(terra)

# =============================================================================
# split_weekly_by_decade.R   (stage 1, run after the cdo.sh blocks)
#
# Cuts the 40-year weekly series that cdo.sh builds (1980-2019, 7-day means
# anchored at 1980-01-01) into the four decades that stages 2-4 read:
#
#     <folder>/<prefix>_80.nc   1980s
#     <folder>/<prefix>_90.nc   1990s
#     <folder>/<prefix>_00.nc   2000s
#     <folder>/<prefix>_10.nc   2010s
#
# Which master series feeds which decade files is the table `jobs` below; the
# second-to-last column of that table says which script reads the result.
#
# A week belongs to the decade of its date stamp. The decade is decided ONCE,
# on the date stamps of the reference series (the masked ERA5-Land soil
# moisture, 2088 weeks), and the same layer numbers are cut from every master,
# exactly as dryevents_detection.R and time_series_mainvar.R do. This is only
# valid if every master has the same weekly grid, so the script first checks
# (headers only, nothing is read or written yet) that the date stamps of layers
# 1..2087 of each master equal the reference. Layer 2088 is not compared: it is
# stamped 2019-12-31 in the ERA5-Land masters (the series ends there) and
# 2020-01-03 in the GLEAM / radiation masters (their source series continue
# past 2019); both are the last layer of the 2010s.
#
# Masters that run beyond 2019 (GLEAM, radiation) are simply cut at layer 2088.
# A master that does not start on 1980-01-04 (e.g. a series built from daily
# files that start in 1979) fails the check and has to be rebuilt with the
# 1980..2019 command in cdo.sh before it can be split.
#
# Existing decade files are kept if their date stamps are exactly the expected
# ones, and the script stops (before writing anything) if one exists but covers
# different dates - delete it and re-run. Files are written to <name>.part.nc
# and renamed when complete, so an interrupted run leaves no half-written file
# that a later run would accept.
#
# Settings: dry_run = TRUE prints the plan and writes nothing; `only` restricts
# the run to some jobs (e.g. only <- "tcc" after rebuilding the cloud-cover master).
# Runtime: reads each master once per decade; the 2010s-only jobs are small.
# =============================================================================

base    <- cdh$weekly_dir
dry_run <- FALSE
only    <- NULL

n_weeks    <- 2088L                                          # 1980-01-01 .. 2019-12-31
ref_master <- "era5land_sm/wsmtot_19802019_masked.nc"        # reference week stamps

decades <- list("80" = c("1980-01-01", "1989-12-31"),
                "90" = c("1990-01-01", "1999-12-31"),
                "00" = c("2000-01-01", "2009-12-31"),
                "10" = c("2010-01-01", "2019-12-31"))
all_dec <- names(decades)

# name = list(master, output prefix, decades to cut, read by)
jobs <- list(
  smtot = list(master = "era5land_sm/wsmtot_19802019_masked.nc", out = "era5land_sm/w_smtot",
               decades = all_dec, used_by = "dryevents_hotweeks_detection_decadal.R, diff_hm_var_suppl-fig.R (2010s)"),
  t2m   = list(master = "t2m_max/wt2m_max_19802019_masked.nc",   out = "t2m_max/wt2m_max",
               decades = all_dec, used_by = "dryevents_hotweeks_detection_decadal.R, diff_hm_var_suppl-fig.R (2010s)"),
  ef    = list(master = "gleam42a_ef/wgleam_ef_19802019.nc",     out = "gleam42a_ef/w_ef",
               decades = all_dec, used_by = "diff_hm_var.R"),
  snr   = list(master = "net_rad/wnet_rad_19802019.nc",          out = "net_rad/w_snr",
               decades = all_dec, used_by = "diff_hm_var.R (net-radiation section)"),
  H     = list(master = "gleam42a_H/wgleam_H_19802019.nc",       out = "gleam42a_H/sshf",
               decades = all_dec, used_by = "diff_hm_var.R (H section)"),
  tcc   = list(master = "era5_tcc/w_tcc_19802019.nc",            out = "era5_tcc/w_tcc",
               decades = "10",   used_by = "diff_hm_var_suppl-fig.R"),
  ssrd  = list(master = "ssrd/wssrd_19802019.nc",                out = "ssrd/w_ssrd",
               decades = "10",   used_by = "diff_hm_var_suppl-fig.R"),
  stru  = list(master = "stru/wstru_19802019.nc",                out = "stru/w_stru",
               decades = "10",   used_by = "diff_hm_var_suppl-fig.R"),
  et    = list(master = "gleam42a_et/wgleam_et_19802019.nc",     out = "gleam42a_et/w_et",
               decades = "10",   used_by = "diff_hm_var_suppl-fig.R")
)
if (!is.null(only)) {
  stopifnot(all(only %in% names(jobs)))
  jobs <- jobs[only]
}

# ---- reference week stamps and the layer numbers of each decade --------------
ref <- as.Date(time(rast(file.path(base, ref_master))))
stopifnot(length(ref) == n_weeks, !anyNA(ref), !is.unsorted(ref), ref[1] == as.Date("1980-01-04"))
idx <- lapply(decades, function(w) which(ref >= as.Date(w[1]) & ref <= as.Date(w[2])))
stopifnot(sum(lengths(idx)) == n_weeks)
cat("Weeks per decade (from", ref_master, "):",
    paste(names(idx), lengths(idx), sep = "=", collapse = "  "), "\n\n")

# ---- plan: check every master and every existing output, header reads only ---
plan <- list(); problems <- character()
for (nm in names(jobs)) {
  j <- jobs[[nm]]
  m <- rast(file.path(base, j$master))
  d <- as.Date(time(m))
  if (length(d) < n_weeks || anyNA(d[seq_len(n_weeks)])) {
    problems <- c(problems, sprintf("%s: %s has %d layers / missing time stamps (need >= %d)",
                                    nm, j$master, nlyr(m), n_weeks))
    next
  }
  d <- d[seq_len(n_weeks)]
  off <- which(d[-n_weeks] != ref[-n_weeks])
  if (length(off) > 0) {
    problems <- c(problems, sprintf(
      "%s: %s is not on the reference weekly grid - layer 1 is %s (expected %s), %d of %d layers differ. Rebuild it with the 1980..2019 command in cdo.sh.",
      nm, j$master, format(d[1]), format(ref[1]), length(off), n_weeks - 1L))
    next
  }
  for (dec in j$decades) {
    out      <- file.path(base, sprintf("%s_%s.nc", j$out, dec))
    expected <- d[idx[[dec]]]
    status   <- "write"
    if (file.exists(out)) {
      have   <- as.Date(time(rast(out)))
      status <- if (length(have) == length(expected) && all(have == expected)) "exists, ok" else "WRONG"
      if (status == "WRONG")
        problems <- c(problems, sprintf(
          "%s: %s exists but covers %s .. %s (%d layers), expected %s .. %s (%d layers). Delete it and re-run.",
          nm, basename(out), format(have[1]), format(have[length(have)]), length(have),
          format(expected[1]), format(expected[length(expected)]), length(expected)))
    }
    plan[[length(plan) + 1]] <- data.frame(job = nm, decade = dec, layers = length(expected),
                                           first = format(expected[1]), last = format(expected[length(expected)]),
                                           file = sub(paste0("^", base, "/"), "", out), status = status)
  }
}
if (length(plan)) print(do.call(rbind, plan), row.names = FALSE)
if (length(problems)) {
  cat("\nProblems found - nothing was written:\n")
  cat(paste0("  - ", problems, collapse = "\n"), "\n")
  stop(length(problems), " problem(s); see above.")
}
if (dry_run) {
  cat("\ndry_run = TRUE: nothing written.\n")
  quit(save = "no", status = 0)
}

# ---- write the missing decade files ------------------------------------------
for (nm in names(jobs)) {
  j    <- jobs[[nm]]
  todo <- Filter(function(p) p$job == nm && p$status == "write", plan)
  if (length(todo) == 0) next
  m <- rast(file.path(base, j$master))
  for (p in todo) {
    dec <- p$decade
    out <- file.path(base, sprintf("%s_%s.nc", j$out, dec))
    tmp <- sub("\\.nc$", ".part.nc", out)
    cat(sprintf("[%s] writing %s (%d layers) ...\n", format(Sys.time(), "%H:%M:%S"), basename(out), p$layers))
    writeCDF(m[[idx[[dec]]]], tmp, varname = tools::file_path_sans_ext(basename(out)),
             overwrite = TRUE, compression = 2, chunksizes = c(ncol(m), nrow(m), 1))
    have <- as.Date(time(rast(tmp)))
    stopifnot(length(have) == p$layers, all(have == as.Date(time(m))[idx[[dec]]]))
    stopifnot(file.rename(tmp, out))
  }
  rm(m); invisible(gc())
}
cat("\nDone.\n")
