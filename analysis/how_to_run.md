# How to run the analysis

The scripts are grouped in six numbered stages; the stage number is the run order. Each stage reads files written by
earlier stages, so a stage cannot be skipped unless its outputs already exist. For the scientific background see the
[README](../README.md).

| Stage | Folder | Main outputs (`<CDH_DATA_DIR>`, `<CDH_RDATA_DIR>`, `<CDH_FIG_DIR>` = the directories set in [`paths.env`](paths.env)) |
|---|---|---|
| 1 | [`1_preprocessing/`](1_preprocessing/) | `<CDH_DATA_DIR>/weekly_ts/**` weekly series and their decade splits (`*_{80,90,00,10}.nc`), `dryness_index/`; percentile series |
| 2 | [`2_event_detection/`](2_event_detection/) | `<CDH_RDATA_DIR>/dry_peaks_80_90_00_10.RData`, `hot_weeks_80_90_00_10.RData`, `<CDH_DATA_DIR>/plotting_output/hot_week_frac.nc` (+ `_decadal` versions) |
| 3 | [`3_hot_week_changes/`](3_hot_week_changes/) | `<CDH_DATA_DIR>/plotting_output/diff_{EF,H,snr}_{onset,persistence}.nc`, `diff_hm_var_{onset,persistence}_2010s.nc` |
| 4 | [`4_energy_budget/`](4_energy_budget/) | `<CDH_DATA_DIR>/plotting_output/abs_H_contr_10_blh<blh>.nc`, `adv_contr_2010s_daily*.nc` |
| 5 | [`5_grouped_analyses/`](5_grouped_analyses/) | figures and tables in `<CDH_FIG_DIR>/` |
| 6 | [`6_map_figures/`](6_map_figures/) | `<CDH_FIG_DIR>/manuscript_maps/{main,appendix}/`, regional statistics tables |

## Conventions

- **Paths.** All paths are set in [`paths.env`](paths.env) (data, R objects and figure directories, raw-data directory,
  PFT file, grid template, cdo / Rscript / python executables); nothing else needs editing to run elsewhere. An
  environment variable of the same name overrides the file, e.g. `CDH_FIG_DIR=/tmp/test Rscript ...` for a test run.
  Start R scripts from the repository root (`Rscript analysis/<stage>/<script>.R`) or set `CDH_ROOT` to it: every R
  script begins by sourcing [`cdh_config.R`](cdh_config.R) from there, and `source()`s other scripts relative to it.
  The Python scripts read `paths.env` through [`6_map_figures/cdh_config.py`](6_map_figures/cdh_config.py) and can be
  started from anywhere; shell commands get the variables with `source analysis/load_paths.sh`.
- **R:** `Rscript analysis/<stage>/<script>.R` from the repository root (R 4.2.0, packages and versions in the
  README).
- **Python:** 3.14 (packages and versions in the README; `CDH_PYTHON` in `paths.env`); use `MPLBACKEND=Agg` for
  headless runs.
- **CDO:** cdo 2.6.1 on the PATH for `cdo.sh`; the R scripts call the executable set as `CDH_CDO_BIN` in `paths.env`.
- **Shared functions.** Helper functions used by several scripts (percentile ranking `compute_perc`, block-wise
  processing `apply_to_raster_blocks`, dry-event and hot-week detection, hot-week fraction, change at hot weeks
  `diff_hmvar`, ...) are defined once in [`cdh_functions.R`](cdh_functions.R); the scripts `source()` it after
  `cdh_config.R`. Cell ids are row-major throughout.
- **Long jobs.** These steps run long and are best started in `tmux` (or another session that survives a logout);
  each is marked "Long job" in its header:
  - `cdo.sh` (stage 1)
  - `time_series_mainvar.R` and `split_weekly_by_decade.R` (stage 1)
  - `dryevents_hotweeks_detection.R` and `dryevents_hotweeks_detection_decadal.R` (stage 2)
  - `diff_hm_var.R` and `diff_hm_var_suppl-fig.R` (stage 3)
  - `H_advection_contr_2010s.R` when the daily advection has to be computed; this step also needs a lot of RAM, and
    the script does not start it with less than `min_free_gb` available (stage 4)
  - the first weeks-before-peak driver, which builds the shared cache (stage 5)
- **Units.** The `units` attribute of the `diff_*.nc` files reads "K per week" for every variable; this is a leftover.
  The actual units are W m-2 for H, unitless for EF, and J m-2 day-1 for net radiation (divide by 86400 for W m-2,
  as the plotting scripts do).

---

## Stage 1 - weekly input series (`1_preprocessing/`)

### `cdo.sh`

Builds the weekly input series with `cdo`, one command per file. With cdo on the PATH, run it as a whole
(`bash analysis/1_preprocessing/cdo.sh`; it reads `paths.env` itself and creates its output folders below
`<CDH_DATA_DIR>`), or run single commands after `source analysis/load_paths.sh`. Two steps need outputs of later
scripts and are therefore commented out in the file: the weekly averaging of the daily advection (done by
`H_advection_contr_2010s.R`, stage 4) and the freeze mask for SoMo.ml (see the FLUXCOM variant in stage 5). Weekly
means are `cdo timselmean,7` over the merged daily record, so the 7-day weeks are anchored at 1980-01-01 and the first
2010s week (labelled 2010-01-01) spans 2009-12-29 to 2010-01-04.

Every weekly master starts on 1980-01-01, so week k is the same 7 days in every file. Each was built from all daily
years available for its product (ERA5 / ERA5-Land 1980-2019, ERA5 radiation 1980-2023, ERA5 precipitation 1980-2022,
GLEAM v4.2a 1980-2024); despite the `_19802019` names, the analysis uses only the first 2088 weeks (1980-2019).

| Block | Output in `<CDH_DATA_DIR>/weekly_ts/` |
|---|---|
| Weekly means of daily ERA5 / GLEAM fields: 2 m temperature max and mean, GLEAM H, GLEAM E, ssrd, z500, precipitation, thermal radiation (stru), net radiation, 10 m wind u/v, total cloud cover, ERA5 LE and H | `t2m_max/wt2m_max_19802019.nc`, `t2m_mean/wt2m_mean_19802019.nc`, `gleam42a_H/wgleam_H_19802019.nc`, `gleam42a_et/wgleam_et_19802019.nc`, `ssrd/`, `era5_z/`, `era5_precip/`, `stru/`, `net_rad/wnet_rad_19802019.nc`, `wind_u/`, `wind_v/`, `era5_tcc/`, `era5_et/`, `era5_H/` |
| Total soil moisture: ERA5-Land layers 1-3 weighted 0.07 / 0.21 / 0.72 | `era5land_sm/wsmtot_19802019.nc` |
| Evaporative fraction: E x 28.36 = LE, then EF = LE / (LE + H) | `gleam42a_ef/wgleam_le_19802019.nc`, `gleam42a_ef/wgleam_ef_19802019.nc` |
| Freeze mask: 1 = non-frozen, 0 = 3-week running-mean 2 m temperature <= 3 degC (first two weeks set to 0) | `t2m_mean/freeze_mask_filled.nc` |
| Apply the freeze mask (`cdo ifthen`) to maximum temperature and soil moisture | `t2m_max/wt2m_max_19802019_masked.nc`, `era5land_sm/wsmtot_19802019_masked.nc` |
| Static field: dryness index = timmean(net radiation) / timmean(precipitation), both over weeks 1-2088 (1980-2019) | `<CDH_DATA_DIR>/dryness_index/DI_19802019.nc` |
| Long-term means over the non-frozen weeks 1-2088 of H, LE and net radiation, and the non-frozen share of weeks (input of `6_map_figures/make_ltmean_1980_2019.py`) | `<CDH_DATA_DIR>/plotting_output/regional_stats/ar6_test/ltmean/` |
| 2010s only, for stage 4: absolute weekly H; daily ERA5 u10, v10 and mean 2 m temperature | `gleam42a_H/sshf_10_abs.nc`, `<CDH_DATA_DIR>/daily_ts/{wind_u,wind_v,t2m_mean}/*_10_prefix.nc` |
| 2010s only, independent data: SoMo.ml soil moisture, FLUXCOM H (8-daily, shifted to week centres) | `somo_sm/wsmtot_20102019.nc`, `fluxcom_H/` |

### `time_series_mainvar.R`

Percentile series of soil moisture and maximum 2 m temperature: the rank of every week within the 1980-2019 record of
its cell (`compute_perc()`), from the freeze-masked masters `era5land_sm/wsmtot_19802019_masked.nc` and
`t2m_max/wt2m_max_19802019_masked.nc`, split by decade. Writes `era5land_sm/SM_pct_<dec>.nc` and
`t2m_max/t2m_max_pct_<dec>.nc` with `<dec>` in 80, 90, 00, 10 (existing files are overwritten). These are the input
of stage 2.1.

### `split_weekly_by_decade.R`

Cuts the 40-year weekly series from `cdo.sh` into the four decades (1980s, 1990s, 2000s, 2010s) that stages 2-4 read,
as `<prefix>_80.nc`, `_90.nc`, `_00.nc`, `_10.nc` (522, 522, 521 and 523 weeks). Run it after `cdo.sh`. A week belongs to the decade of its date stamp; the layer numbers are decided once, on
the masked soil-moisture series, and cut from every master, which is only valid if all masters share the same weekly
grid. The script therefore compares the date stamps of every master with the reference first (headers only, nothing is
read or written yet), does the same for decade files that already exist, and stops before writing anything if a master
is off the grid or an existing file covers other dates. Correct existing files are kept; new ones are written as
`*.part.nc` and renamed when complete. Set `dry_run <- TRUE` at the top to see the plan only, or `only <- "tcc"` to
restrict the run to some of the jobs.

| Master (in `weekly_ts/`) | Decade files | Read by |
|---|---|---|
| `era5land_sm/wsmtot_19802019_masked.nc` | `era5land_sm/w_smtot_<dec>.nc` | 2.2; `diff_hm_var_suppl-fig.R` (2010s) |
| `t2m_max/wt2m_max_19802019_masked.nc` | `t2m_max/wt2m_max_<dec>.nc` | 2.2; `diff_hm_var_suppl-fig.R` (2010s) |
| `gleam42a_ef/wgleam_ef_19802019.nc` | `gleam42a_ef/w_ef_<dec>.nc` | `diff_hm_var.R` |
| `net_rad/wnet_rad_19802019.nc` | `net_rad/w_snr_<dec>.nc` | `diff_hm_var.R` (net-radiation section) |
| `gleam42a_H/wgleam_H_19802019.nc` | `gleam42a_H/sshf_<dec>.nc` | `diff_hm_var.R` (H section) |
| `era5_tcc/w_tcc_19802019.nc`, `ssrd/wssrd_19802019.nc`, `stru/wstru_19802019.nc`, `gleam42a_et/wgleam_et_19802019.nc` | `era5_tcc/w_tcc_10.nc`, `ssrd/w_ssrd_10.nc`, `stru/w_stru_10.nc`, `gleam42a_et/w_et_10.nc` (2010s only) | `diff_hm_var_suppl-fig.R` |

The masters must start on 1980-01-04, the stamp of the first 7-day mean of a record that starts on 1980-01-01 (a master
built from daily files that start earlier is off the grid and is rejected). GLEAM and radiation masters that run past
2019 are cut at week 2088.

---

## Stage 2 - dry events and hot weeks (`2_event_detection/`)

Two independent scripts, one per threshold version (definitions of dry event, hot week, onset and persistence are in
the README). Both are long jobs; run them in tmux.

| # | Script | Reads | Writes |
|---|---|---|---|
| 2.1 | `dryevents_hotweeks_detection.R` | percentile series `era5land_sm/SM_pct_<dec>.nc`, `t2m_max/t2m_max_pct_<dec>.nc` (made by `time_series_mainvar.R`, stage 1) | in this order: (1) dry events in `<CDH_RDATA_DIR>/dry_peaks_80_90_00_10.RData` (objects `dry_events_80`, `_90`, `_00`, `_10`: start, peak and end week of every dry event, per cell); (2) hot weeks in `hot_weeks_80_90_00_10.RData` (objects `hot_weeks_80`, `_90`, `_00`, `_10`: per cell and dry event, the indices of the onset and persistence weeks); (3) `<CDH_DATA_DIR>/plotting_output/hot_week_frac.nc` (median over dry events of the share of hot weeks between dry start and peak, per decade, in percent) |
| 2.2 | `dryevents_hotweeks_detection_decadal.R` | decade-split, already masked weekly series `era5land_sm/w_smtot_<dec>.nc`, `t2m_max/wt2m_max_<dec>.nc` (made by `split_weekly_by_decade.R`, stage 1) | the decadal-threshold version (percentiles ranked within each decade) of 2.1: `dry_peaks_80_90_00_10_decadal.RData`, `hot_weeks_80_90_00_10_decadal.RData`, `hot_week_frac_decadal.nc` |

Downstream scripts load the `<CDH_RDATA_DIR>/*.RData` files by name and expect the objects `dry_events_80/90/00/10`
(in `dry_peaks_80_90_00_10.RData`) and `hot_weeks_80/90/00/10` (in `hot_weeks_80_90_00_10.RData`).

---

## Stage 3 - changes at hot weeks (`3_hot_week_changes/`)

- **`diff_hm_var.R`** - for each decade and for onset and persistence weeks, the week-to-week changes
  `x[week] - x[week-1]` of H, net radiation and EF at the hot weeks, per cell (`diff_hmvar()` applied block-wise), and
  their median. Reads the stage-2 RData files and the decade files `gleam42a_H/sshf_<dec>.nc`,
  `net_rad/w_snr_<dec>.nc`, `gleam42a_ef/w_ef_<dec>.nc` (from `split_weekly_by_decade.R`, stage 1). Writes
  `<CDH_RDATA_DIR>/diff_hm_var.RData` (objects `diff_<VAR>_<dec>_<phase>`; it also holds the dry events and hot
  weeks, which `dryness_offset_diffs.R` in stage 5 reads) and the median maps
  `plotting_output/diff_{H,snr,EF}_{onset,persistence}.nc` (variables `diff_<VAR>_<phase>_<dec>`). Results that are
  already in `diff_hm_var.RData` are not computed again; delete the file to start over.
- **`diff_hm_var_suppl-fig.R`** - the same change for the six supplementary variables (soil moisture, 2 m max
  temperature, cloud cover, ssrd, stru, evapotranspiration), 2010s only. Writes
  `plotting_output/diff_hm_var_{onset,persistence}_2010s.nc`.

---

## Stage 4 - H and advection contributions, 2010s (`4_energy_budget/`)

**`H_advection_contr_2010s.R`** computes, for the onset and persistence weeks of the 2010s, the temperature tendency
of the boundary layer due to H (`H / (rho cp blh)`, `rho = 1.15 kg m-3`, `cp = 1005 J kg-1 K-1`, from weekly |H|) and
due to horizontal advection (`-(u dT/dx + v dT/dy)` formed from *daily* fields and averaged to weeks afterwards, so that
the eddy term is kept). It calls `cdo` itself for the weekly averaging.

Inputs (from stage 1, 2010s blocks of `cdo.sh`): `weekly_ts/gleam42a_H/sshf_10_abs.nc`, daily
`daily_ts/{wind_u,wind_v,t2m_mean}/*_10_prefix.nc`; and `hot_weeks_80_90_00_10.RData`, `dry_peaks_80_90_00_10.RData`.

Parameters are `key=value` arguments, all optional:

```bash
Rscript analysis/4_energy_budget/H_advection_contr_2010s.R                                    # blh=1500, H + advection
Rscript analysis/4_energy_budget/H_advection_contr_2010s.R blh=1000,1500,2000 run_adv=FALSE   # H only, several boundary layer heights
```

| Parameter | Meaning |
|---|---|
| `blh` | boundary layer height in m (one output file per value) |
| `run_H`, `run_adv` | switch the H part and the advection part on/off |
| `adv_variants` | `signed`, `abs` or both (weekly mean of advection, or of its absolute value) |

Outputs in `<CDH_DATA_DIR>/plotting_output/`: `abs_H_contr_10_blh<blh>.nc` and
`adv_contr_2010s_daily[_abs].nc` (variables `adv_contr_2010s_daily[_abs]_{onset,persistence}`).

The first run computes the daily advection and writes it to `daily_ts/advection/` (`dadv_10_prefix.nc`,
`wadv_10[_abs]_Kperweek.nc`); this is a long job that needs a lot of RAM, and the script does not start it with less
than `min_free_gb` (220 GB) available. Later runs reuse these files and only extract the hot weeks.

**Boundary layer height.** `blh` is the only place where the boundary layer height enters: the default (1500 m) is
set in the `params` block at the top of the script, and any value can be passed as an argument. The manuscript uses
1500 m, with 1000 m and 2000 m as sensitivity (appendix). For the sensitivity only the H part has to be run again:

```bash
Rscript analysis/4_energy_budget/H_advection_contr_2010s.R blh=1000,2000 run_adv=FALSE
```

`manuscript_maps.py` (stage 6) then reads `abs_H_contr_10_blh{1000,1500,2000}.nc` and makes the sensitivity maps and
bar charts.

---

## Stage 5 - analyses pooled by dryness class or PFT (`5_grouped_analyses/`)

### Terminology

- **Grouping scheme** - one way of sorting every 0.25 degree cell into a few named categories. There are two:
  **dryness** (4 long-term Budyko-aridity classes: humid `<0.7`, transitional `0.7-1.2`, semi-arid `1.2-2`, arid `>2`)
  and **PFT** (7 dominant plant functional types + a "Mixed / Co-dominant" class).
- **Provider** - the object for one scheme, built with `get_group_provider("dryness" | "pft")` from
  [`shared/grouping_schemes.R`](5_grouped_analyses/shared/grouping_schemes.R): `scheme`, `cell_group` (category of each
  of the 1,036,800 cells, `NA` if unclassified), `levels`, `labels`, `isolate_levels` (categories that need their own
  scale in some plots), `source_note`.
- **Core** - one file per analysis, `<analysis>_core.R`, holding the logic (read data, statistics, plot). It knows
  nothing about a specific scheme; it takes a provider as its first argument.
- **Driver** - a short script that runs one core for one scheme with the layout choices that belong to that scheme.
  **The driver is the file you run.**

### What to run

| Analysis | Folder | Core | Drivers (run these) | Output in `<CDH_FIG_DIR>/` |
|---|---|---|---|---|
| Weeks-before-peak composite | `weeks_prior_peak/` | `weeks_prior_peak_barplot_core.R` | `weeks_prior_peak_barplot_{dryness,pft}.R`, `weeks_prior_peak_barplot_dryness_fluxcom.R` | `weeks_prior_peak_barplot_<scheme>_<var>.png`, area CSV |
| ... as table | `weeks_prior_peak/` | - | `weeks_prior_peak_table_dryness.R` | `weeks_prior_peak_median_change_by_dryness.xlsx` |
| Hot-week fraction boxplots | `hot_week_fraction/` | `boxplot_hot_week_frac_core.R` | `boxplot_hot_week_frac_{dryness,pft}.R` | one grid PNG + one CSV |
| Distributions of the changes, all decades | `diff_var_distributions/` | `ridgeline_diff_vars_core.R` | `ridgeline_diff_vars_{dryness,pft}_decades.R` | `<scheme>_ridgeline_...png` |
| Distributions of the changes, 2010s, onset vs persistence | `diff_var_distributions/` | `violin_split_diff_vars_core.R` (sources the ridgeline core) | `violin_split_diff_vars_{dryness,pft}_2010s.R` | `<scheme>_violin_2010s_split.png` |

Every driver has a short configuration block at the top (typically `plot_variable <- "EF"`, the decades, layout
numbers); edit the driver, not the core. To run one:

```bash
Rscript analysis/5_grouped_analyses/diff_var_distributions/ridgeline_diff_vars_dryness_decades.R   # from the repository root
```

### Prerequisites and caches

- Stage-5 analyses read the event indices from stage 2 and, depending on the analysis, the 2m maximum-temperature
  percentile series (stage 1), the hot-week fraction (stage 2) or the changes at hot weeks (stage 3).
- The weeks-before-peak drivers need `offset_diffs_<var>.rds` (per-event changes tagged with the weeks-before-peak
  offset). Create them once with `weeks_prior_peak/dryness_offset_diffs.R` (loops over EF, H, snr; reads
  `diff_hm_var.RData` from stage 3; 2010s).
- The weeks-before-peak analysis caches an intermediate result (`weeks_prior_peak_raw.rds`) in
  `<CDH_RDATA_DIR>/` the first time any of its drivers runs (a long job); every later driver, for any scheme and
  variable, reuses it, and so does `weeks_prior_peak_table_dryness.R`. To force a rebuild delete the `.rds`.
- **FLUXCOM variant** (independent data: events from SoMo.ml, colours from FLUXCOM H): needs the 2010s SoMo.ml and
  FLUXCOM blocks of `cdo.sh`; run `weeks_prior_peak/fluxcom_SoMo_events.R` (writes `somo_events_10.RData`,
  `hot_weeks_10_FluxCom_SoMo.RData`). On its first run this script writes the 2010s freeze mask
  `t2m_mean/freeze_mask_filled_10.nc` and then stops because the masked SoMo.ml series is missing: run the two
  commented-out SoMo.ml freeze-mask lines of `cdo.sh`, then start the script again. Then run `fluxcom_offset_diffs.R`, then
  `weeks_prior_peak_barplot_dryness_fluxcom.R`. That driver passes its own cache and CSV paths on purpose, so it does
  not touch the ERA5-Land caches; keep those arguments.

### Adding a scheme

Add a `get_*_provider()` to `shared/grouping_schemes.R`, copy the closest sibling driver and swap the provider. Check
two things: whether a category with an extreme, tightly concentrated distribution (e.g. `>2` for EF) needs
`isolate_levels` so that it does not flatten the other panels, and whether the driver's layout numbers
(`groups_per_block`, `n_cols`, ...) suit the new number of categories.

---

## Stage 6 - manuscript maps and regional statistics (`6_map_figures/`)

The scripts import each other (`ipcc_regions.py`, `cdh_config.py`), so keep them in one folder; they can be started
from anywhere.

```bash
MPLBACKEND=Agg python analysis/6_map_figures/manuscript_maps.py   # python = CDH_PYTHON in paths.env
```

- **`manuscript_maps.py`** (a `# %%` cell script; also runs cell by cell in VS Code or Jupyter) - every map, histogram
  and bar chart of the manuscript, with the IPCC AR6 region outlines on the maps, saved to
  `<CDH_FIG_DIR>/manuscript_maps/main` and `/appendix`:
  main text - hot-week fraction 1980s-2010s (maps and histograms); H / advection / both as dominant temperature flux
  (2010s onset and persistence, maps and bar charts); absolute change in H, snr and EF (maps and histograms).
  Appendix - hot-week fraction with decadal thresholds; dryness index (map and histogram) and PFT; median temperature
  change by H (blh 1500 m with 1000/2000 m sensitivity) and advection; similarity of the changes in H with those in
  EF and snr (maps and bar charts); changes in the six supplementary variables (maps and histograms); relative
  changes. Inputs: `hot_week_frac.nc`, `hot_week_frac_decadal.nc`, `diff_*_{onset,persistence}.nc`,
  `diff_hm_var_*_2010s.nc`, `abs_H_contr_10_blh*.nc`, `adv_contr_2010s_daily_abs.nc`,
  `ltmean_1980_2019_nonfrozen.nc`, `DI_19802019.nc`.
- **Regional statistics** (IPCC AR6 land regions; defaults write to `<CDH_DATA_DIR>/plotting_output/regional_stats/ar6_test/`,
  override with `--dir`). Run in this order:
  1. `make_ltmean_1980_2019.py` - combines the long-term means of the "Long-term means" block of `cdo.sh` (H, net
     radiation, LE over the non-frozen weeks 1980-2019, and the non-frozen share) into
     `ltmean_1980_2019_nonfrozen.nc` and adds EF = LE / (LE + H) of the long-term means; the baseline for the
     relative changes.
  2. `regional_summary_stats.py` - area-weighted regional statistics of the changes (absolute and relative) and of the
     hot-week fractions; writes the four manuscript tables `clean_*_by_region.csv`. Regions without dry events are
     reported but not analysed.

---

## Known gaps and manual steps

This is the place where re-running the code does not reproduce the existing files without human intervention.

1. **2010s daily inputs.** The 2010s daily inputs for stage 4 are selected from 2009-12-29 to 2019-12-30 in
   `cdo.sh`, whereas the stage-4 hot-week indices reach week 523 and need data to 2019-12-31; check the date range
   before re-creating them.
2. **SoMo.ml freeze mask.** The two SoMo.ml freeze-mask lines of `cdo.sh` are commented out and have to be run by hand
   between two runs of `fluxcom_SoMo_events.R` (stage 5, FLUXCOM variant).
