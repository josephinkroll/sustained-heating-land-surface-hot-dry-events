# Sustained heating of the land surface as hot-dry events persist

Code for the analysis of compound hot-dry events (cDH): the role of the sensible heat flux (H), driven by net
radiation (snr) and modulated by the evaporative fraction (EF), during compound hot-dry events across the globe,
1980-2019 (decades 1980s-2010s).

**Status:** manuscript in revision (2026). **Citation:** to be added on publication.

## Repository layout

| Folder | Purpose |
|---|---|
| [`analysis/`](analysis/) | Everything needed to reproduce the analysis and the figures, in six numbered stages. **Start with [`analysis/how_to_run.md`](analysis/how_to_run.md).** |

## Method in brief

- **Data:** weekly series (7-day means, anchored at 1980-01-01) on the 0.25 degree grid (1440 x 720), 1980-2019 =
  2088 weeks, analysed in four decades (1980s, 1990s, 2000s, 2010s). Weeks with a cold 3-week mean 2 m temperature
  (<= 3 degC) are masked ("non-frozen" mask).
- **Dry events** (soil moisture): per grid cell, weekly total soil moisture is converted to percentiles over the full
  record. A dry event is a spell with a weekly percentile <= 5; its peak is the driest week and it starts/ends where
  the percentile is >= 10.
- **Hot weeks:** between the start and the peak of a dry event, weeks whose maximum 2 m temperature percentile is
  >= 95. A hot week is an **onset** week if both preceding weeks were below the 95th percentile, and a
  **persistence** week if at least one of them was at or above it. A second version ranks the percentiles within each
  decade instead of over the full record (appendix).
- **Changes at hot weeks:** week-to-week change of H, EF and net radiation at onset and persistence weeks, per cell and
  decade; regional statistics for the IPCC AR6 land regions.
- **Energy budget (2010s):** contribution of H to the temperature change of the boundary layer compared with the
  contribution of horizontal temperature advection (advection computed from daily fields), including a sensitivity to
  the boundary layer height.
- **Groupings:** results are pooled by long-term dryness class (4 Budyko-type aridity classes) and by dominant plant
  functional type (7 classes + mixed).

## Pipeline

| Stage | Folder (in `analysis/`) | What it does |
|---|---|---|
| 1 | `1_preprocessing/` | Weekly input series with `cdo` (plus dryness index and long-term means), split into decades; percentile series of soil moisture and maximum temperature |
| 2 | `2_event_detection/` | Dry events, hot weeks (onset/persistence), hot-week fraction; decadal-threshold version |
| 3 | `3_hot_week_changes/` | Week-to-week change of H, EF, net radiation (and six further variables) at hot weeks |
| 4 | `4_energy_budget/` | H and advection contributions to hot-week temperature (2010s), boundary-layer-height sensitivity |
| 5 | `5_grouped_analyses/` | Analyses pooled by dryness class / plant functional type: weeks-before-peak composites, hot-week fractions, distributions of the changes |
| 6 | `6_map_figures/` | All manuscript maps, IPCC AR6 regional statistics |

Run order, inputs, outputs and the manual steps are in [`analysis/how_to_run.md`](analysis/how_to_run.md).

## Data

Data are not stored in this repository. All inputs are public products; the scripts read them from a directory of raw
products (on the ECOCLIM server `/mnt/share/data/...`) and write everything else to the directories set in
[`analysis/paths.env`](analysis/paths.env) (see below):

| Input | Product | Used for |
|---|---|---|
| 2 m temperature (daily mean and maximum), radiation, precipitation, 10 m wind, cloud cover, 500 hPa geopotential | ERA5 (0.25 degree, daily) | hot weeks, net radiation, dryness index, advection |
| Soil moisture (layers 1-3) | ERA5-Land (0.25 degree, daily) | dry events |
| Sensible heat flux H, evaporation E (-> latent heat flux, evaporative fraction EF = LE / (LE + H)) | GLEAM v4.2a (daily) | changes in H and EF, H contribution |
| Sensible heat flux H (8-daily) | FLUXCOM (RS_V006, EBC-ALL, MLM-ALL) | independent check of the H changes |
| Soil moisture (layers 1-3) | SoMo.ml v1 | independent dry-event detection |
| Plant functional types | ESA CCI land cover, 14 PFT (1992-2022) | PFT grouping |
| Grid template | any NetCDF on the 0.25 degree grid (1440 x 720, variables `lon`, `lat`); here one year of the GLEAM v4.2a daily E file | cell areas and latitude weights only, its data values are not used |
| Dryness index | derived: mean net radiation / mean precipitation over 1980-2019 (ERA5) | dryness grouping |
| AR6 land regions | IPCC AR6 via `regionmask` | regional statistics |

Directory layout used by the scripts (the three output roots are `CDH_DATA_DIR`, `CDH_RDATA_DIR` and `CDH_FIG_DIR` in
`analysis/paths.env`; the values in brackets are those on the ECOCLIM server):

- `CDH_DATA_DIR` (`/mnt/share/scratch/jk1375/Data/CDH/`) - weekly/daily series (`weekly_ts/`, `daily_ts/`),
  `dryness_index/`, and `plotting_output/` (maps and tables that the figure scripts read)
- `CDH_RDATA_DIR` (`/mnt/share/scratch/jk1375/Rdata/cDH/revisions/`) - intermediate R objects (event indices, caches)
- `CDH_FIG_DIR` (`/mnt/share/scratch/jk1375/Figures/cDH/revisions/`) - figures and tables

## Software

Tested with R 4.2.0 (`terra` 1.5.21, `ncdf4` 1.19, `data.table` 1.15.2, `ggplot2` 3.4.4, `scico` 1.5.0,
`cowplot` 1.1.3, `dplyr` 1.1.4, `tidyr` 1.3.1, `scales` 1.3.0, `ggridges` 0.5.6, `vioplot` 0.4.0, `fields` 15.2,
`openxlsx` 4.2.5.2), Python 3.14 (`numpy` 2.3.4, `xarray` 2025.10.1, `matplotlib` 3.10.7, `cartopy` 0.25.0,
`pandas` 2.3.3, `regionmask` 0.13.0, `cmcrameri` 1.8) and CDO 2.6.1.

## Running it on another machine

All paths are collected in [`analysis/paths.env`](analysis/paths.env): the three output roots above, the raw-data
directory, the PFT file, the grid template, and the `cdo`, `Rscript` and `python` executables. Edit those lines and
nothing else in the code needs to change. An environment variable of the same name overrides the file, which is
convenient for test runs (`CDH_FIG_DIR=/tmp/test Rscript ...`).

- **R:** start the scripts from the repository root (`Rscript analysis/2_event_detection/dryevents_hotweeks_detection.R`) or set
  `CDH_ROOT` to it. Each script begins by sourcing `analysis/cdh_config.R`, which reads `paths.env` and defines the
  list `cdh` (`cdh$weekly_dir`, `cdh$rdata_dir`, ...). Helper functions used by several scripts are defined once in
  `analysis/cdh_functions.R`; scripts that `source()` it or another script find it through `cdh$code_dir`.
- **Python:** the scripts in `analysis/6_map_figures/` import `cdh_config.py`, which finds `paths.env` itself, so they
  can be started from any folder.
- **Shell:** `source analysis/load_paths.sh` exports the variables (`cdo.sh` does it itself).

## Notebook outputs

Jupyter notebooks are stripped of their outputs on commit by `nbstripout`; after a fresh clone run
`nbstripout --install`.
