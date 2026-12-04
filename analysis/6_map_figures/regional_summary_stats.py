#!/usr/bin/env python
"""Regional (IPCC AR6 land region) summary statistics of the cDH composite changes.

For every AR6 land region, decade (1980s..2010s), phase (onset / persistence) and variable
(H, EF, snr) this reports the AREA-WEIGHTED MEAN of the per-cell composite change
(``diff_<var>_<phase>.nc``, the per-cell median week-to-week change at hot-week onset /
persistence) in ABSOLUTE units, and the same change RELATIVE to the cell's long-term
mean (weeks 1..2088 = 1980-2019, NON-FROZEN weeks only, ``ltmean_1980_2019_nonfrozen.nc`` from
make_ltmean_1980_2019.py; the all-weeks baseline of the first version is ``ltmean_1980_2019_allweeks.nc``).

Units: H, snr in W m-2 (snr file is J m-2 day-1 -> /86400, as in manuscript_maps.py); EF unitless.

Columns of ``regional_summary_stats_long.csv``
  n_cells_region    cells whose centre lies in the AR6 land polygon
  n_valid           cells of the region with a (plausible) composite change AND a long-term mean
  coverage_pct      100 * n_valid / n_cells_region
  n_excl_implaus    cells dropped because |dEF| > 1 (EF is bounded in [0,1], so |dEF| > 1 is a
                    ratio blow-up; weekly EF = LE/(LE+H) is unbounded) -- EF only
  mean_abs          area-weighted mean of the change (absolute units)
  median_abs        area-weighted median of the change
  iqr_abs           area-weighted interquartile range (Q75 - Q25) of the per-cell change (spatial spread over the
                    region's cells; same quantile convention as the median)
  mean_lt          area-weighted mean of the long-term mean over the SAME cells
  rel_ratio_pct     100 * mean_abs / mean_lt   ("ratio of means", HEADLINE relative change:
                    stable where single cells have a ~0 baseline)
  rel_cellmean_pct  area-weighted mean of the per-cell 100*change/long-term-mean, using only
                    cells whose long-term mean >= CELL_FLOOR (H, snr: 5 W m-2; EF: 0.05)
  rel_cellmedian_pct  area-weighted median of the same per-cell percentages
  rel_cell_iqr_pct  area-weighted interquartile range (Q75 - Q25) of the same per-cell percentages
  n_rel_cell       number of cells entering the two per-cell columns
  analysed          False for regions in which dry events (practically) do not occur: fewer than
                    ipcc_regions.MIN_FOOTPRINT_CELLS (100) cells with a dry-event composite in any decade
                    (GIC, RAR, EAN, WAN).  These rows keep n_cells_region / n_valid / coverage_pct but ALL
                    statistic columns are NaN, and the cells are not pooled into ALL_LAND.
                    List: regional_analysed_regions.csv.
Region "ALL_LAND" pools all cells of the analysed regions.

Other outputs
  regional_summary_2010s_wide.csv   2010s, one row per analysed region, REGIONAL MEDIANS: ``median_abs_*``,
                    ``iqr_abs_*``, ``rel_cellmedian_pct_*`` (median of the per-cell % change), ``rel_cell_iqr_pct_*`` for
                    every var x phase (+ n_valid)
  regional_hot_week_frac_long.csv   regional area-weighted MEDIAN (+ IQR) of the per-cell hot-week fraction (%) for the two
                    threshold versions (``fixed`` = 1980-2019 percentiles = hot_week_frac.nc; ``decadal`` = percentiles
                    ranked within each decade = hot_week_frac_decadal.nc) x 4 decades x analysed regions (+ ALL_LAND)
  Four manuscript tables (rows = analysed regions in AR6 order + pooled ALL_LAND; every statistic as area-weighted
  median | area-weighted IQR; 3 header rows; UTF-8 with BOM so Excel shows the Greek letters):
  clean_rel_change_2010s_by_region.csv   relative change (% of the long-term mean) of H, EF, snr: onset | persistence
  clean_abs_change_2010s_by_region.csv   absolute change of H, EF, snr (W m-2, EF unitless; EF 3 decimals, rest 2)
  clean_hot_week_frac_40yr_threshold_by_region.csv   hot-week fraction, 4 decades, percentiles from the full 1980-2019 record
  clean_hot_week_frac_decadal_threshold_by_region.csv   hot-week fraction, 4 decades, percentiles ranked within each decade

Median / IQR conventions.  Per cell, diff_<var>_<phase>.nc is already the MEDIAN over hot weeks of the absolute week-to-week
change (diff_hm_var.R), and hot_week_frac*.nc the median over dry events of the per-event hot-week fraction
(dryevents_hotweeks_detection.R).  The regional value is the area-weighted median over cells (ir.weighted_median) of these
per-cell medians; the relative change is the per-cell 100*change/long-term mean (cells above the long-term-mean floor).
The IQR next to it (ir.weighted_iqr, Q75 - Q25, same quantile convention) is the spread of those per-cell values across the
region's cells, i.e. spatial heterogeneity within the region, not an uncertainty of the median.

Run:  python regional_summary_stats.py [--dir DIR]
"""
import argparse
import csv
import os
import numpy as np
import pandas as pd
import xarray as xr

import cdh_config as cfg   # paths (analysis/paths.env)
import ipcc_regions as ir

PO = cfg.PLOT_DIR
DEFAULT_DIR = f"{PO}/regional_stats/ar6_test"
LTMEAN_NAME = "ltmean_1980_2019_nonfrozen.nc"   # long-term mean baselines (non-frozen weeks only)

DECADES = ["80", "90", "00", "10"]
DECADE_LABELS = {"80": "1980s", "90": "1990s", "00": "2000s", "10": "2010s"}
PHASES = ["onset", "persistence"]
VARS = {
    # div: divisor to reach the reported units; max_abs: physical bound of |change| (None = no bound)
    "H": dict(div=1.0, units="W m-2", max_abs=None, cell_floor=5.0),
    "snr": dict(div=86400.0, units="W m-2", max_abs=None, cell_floor=5.0),
    "EF": dict(div=1.0, units="1", max_abs=1.0, cell_floor=0.05),
}


# hot-week fraction of dry events: two threshold versions (see dryevents_hotweeks_detection_decadal.R header)
HOT_FRAC_NC = {"fixed": "hot_week_frac.nc",            # percentile ranks against the full 1980-2019 record
               "decadal": "hot_week_frac_decadal.nc"}  # percentile ranks within each decade
HOT_FRAC_DECADES = ["1980s", "1990s", "2000s", "2010s"]


def hot_week_frac_by_region(po, like, ridx, w, analysed):
    """Regional area-weighted MEDIAN (+ IQR) of the per-cell hot-week fraction (%), long format.
    Per cell the nc holds the median over dry events of 100 * (#hot weeks / #weeks from dry start to peak).
    Only analysed regions (+ pooled ALL_LAND); ``n_cells`` = cells with a value."""
    an_list = sorted(analysed)
    rows = []
    for thr, fname in HOT_FRAC_NC.items():
        ds = xr.open_dataset(os.path.join(po, fname))
        for dec in HOT_FRAC_DECADES:
            da = ds[f"hot_week_frac_{dec}"]
            assert da.shape == like.shape and np.array_equal(da["lat"].values, like["lat"].values) \
                and np.array_equal(da["lon"].values, like["lon"].values), f"grid mismatch in {fname}"
            x = da.values.ravel().astype(float)
            ok = np.isfinite(x) & np.isfinite(ridx)
            for r in an_list + ["ALL_LAND"]:
                sel = ok & (np.isin(ridx, an_list) if r == "ALL_LAND" else ridx == r)
                code, name = ("ALL_LAND", "All analysed AR6 land regions") if r == "ALL_LAND" \
                    else (ir.LAND.abbrevs[r], ir.LAND.names[r])
                rows.append(dict(threshold=thr, decade=dec, region=code, region_name=name, n_cells=int(sel.sum()),
                                 median_pct=ir.weighted_median(x[sel], w[sel]) if sel.any() else np.nan,
                                 iqr_pct=ir.weighted_iqr(x[sel], w[sel]) if sel.any() else np.nan))
        ds.close()
    return pd.DataFrame(rows)


def _fmt(v, nd):
    """Fixed-decimal string; blank for NaN; no negative zero ('-0.00')."""
    if v is None or not np.isfinite(v):
        return ""
    v = round(float(v), nd)
    return f"{(v if v != 0 else 0.0):.{nd}f}"


# ---- manuscript tables -------------------------------------------------------------------------------------------
SYM = {"H": "ΔH", "EF": "ΔEF", "snr": "Δsnr"}
TABLE_VARS = ["H", "EF", "snr"]                    # column-group order in the change tables
# hot-week table per threshold version: (file name, wording in the banner header)
CLEAN_HOT = {"fixed": ("clean_hot_week_frac_40yr_threshold_by_region.csv", "40-year percentile threshold"),
             "decadal": ("clean_hot_week_frac_decadal_threshold_by_region.csv", "decade-based percentile threshold")}
# change tables: file name, (median column, IQR column) of the long table, unit shown per variable, decimals per variable
# (abs. dEF is ~0.00 +- 0.02 -> 3 decimals; at 2 decimals nearly all regions tie at 0.00 / +-0.01)
CLEAN_CHANGE = {
    "rel": ("clean_rel_change_2010s_by_region.csv", ("rel_cellmedian_pct", "rel_cell_iqr_pct"),
            {"H": "%", "EF": "%", "snr": "%"}, {"H": 2, "EF": 2, "snr": 2}),
    "abs": ("clean_abs_change_2010s_by_region.csv", ("median_abs", "iqr_abs"),
            {"H": "W m-2", "EF": "", "snr": "W m-2"}, {"H": 2, "EF": 3, "snr": 2}),
}


def _write_csv(path, rows):
    with open(path, "w", newline="", encoding="utf-8-sig") as f:
        csv.writer(f).writerows(rows)


def write_clean_tables(out_dir, df, hf):
    """The four manuscript tables (3 header rows, UTF-8 with BOM).  ``df`` = long stats table, ``hf`` = hot-week
    fraction table.  Rows = analysed regions in AR6 order + pooled ALL_LAND; every statistic = area-weighted median
    followed by its area-weighted IQR; empty cell = no value.  Returns the four paths."""
    paths = []
    # ---- hot-week fraction (1 decimal): 4 decades x (median | IQR), one table per threshold version --------------
    names = hf[["region", "region_name"]].drop_duplicates().set_index("region")["region_name"]
    for thr, (fname, label) in CLEAN_HOT.items():
        lut = hf[hf.threshold == thr].set_index(["region", "decade"])
        rows = [["", "", f"Percentage of hot weeks during dry events ({label})"] + [""] * (2 * len(HOT_FRAC_DECADES) - 1),
                ["", ""] + [c for d in HOT_FRAC_DECADES for c in (d, "")],
                ["Region", "Region name"] + ["median", "IQR"] * len(HOT_FRAC_DECADES)]
        for code in names.index:
            rows.append([code, names[code]] + [_fmt(lut[c].get((code, d), np.nan), 1)
                                              for d in HOT_FRAC_DECADES for c in ("median_pct", "iqr_pct")])
        paths.append(os.path.join(out_dir, fname))
        _write_csv(paths[-1], rows)
    # ---- 2010s change (onset | persistence) x (dH, dEF, dsnr) x (median | IQR), one table for rel., one for abs. ---
    d10 = df[(df.decade == "2010s") & df.analysed]
    lut = d10.set_index(["region", "var", "phase"])
    for kind in ("rel", "abs"):
        fname, (c_med, c_iqr), unit, nd = CLEAN_CHANGE[kind]
        grp = [f"{SYM[v]} ({unit[v]})" if unit[v] else SYM[v] for v in TABLE_VARS]
        rows = [["", ""] + [c for ph in PHASES for c in [f"{ph.capitalize()} (2010s)"] + [""] * (2 * len(TABLE_VARS) - 1)],
                ["", ""] + [c for _ in PHASES for g in grp for c in (g, "")],
                ["Region", "Region name"] + ["median", "IQR"] * (len(PHASES) * len(TABLE_VARS))]
        for code, name in d10[["region", "region_name"]].drop_duplicates().itertuples(index=False):
            rows.append([code, name] + [_fmt(lut.at[(code, v, ph), c], nd[v])
                                        for ph in PHASES for v in TABLE_VARS for c in (c_med, c_iqr)])
        paths.append(os.path.join(out_dir, fname))
        _write_csv(paths[-1], rows)
    return paths


def get_decade_var(ds, base_name, decade):
    """Decade-suffixed variable, tolerating the stray space ('diff_H_onset _90') in some files."""
    for cand in (f"{base_name}_{decade}", f"{base_name} _{decade}"):
        if cand in ds.data_vars:
            return ds[cand]
    raise KeyError(f"{base_name}_{decade} not in {list(ds.data_vars)}")


def region_rows(x, lt, w, ridx, var, n_region_cells, analysed):
    """One dict per region (+ ALL_LAND) for one field. x, lt, w, ridx are flat arrays.
    ``analysed``: set of region numbers in which dry events are analysed; regions outside it get
    NO statistics (NaN, analysed=False) and are excluded from the pooled ALL_LAND row."""
    cfg = VARS[var]
    fin = np.isfinite(x)
    implaus = fin & (np.abs(x) > cfg["max_abs"]) if cfg["max_abs"] else np.zeros_like(fin)
    ok = fin & ~implaus & np.isfinite(lt) & np.isfinite(ridx)

    xs, ls, ws, rs = x[ok], lt[ok], w[ok], ridx[ok].astype(int)
    excl_r = ridx[implaus & np.isfinite(ridx)].astype(int)
    an_list = sorted(analysed)
    rows = []
    for r in list(range(len(ir.LAND))) + ["ALL_LAND"]:
        if r == "ALL_LAND":
            sel = np.isin(rs, an_list)
            n_excl = int(np.isin(excl_r, an_list).sum())
            n_reg = int(sum(n_region_cells[k] for k in an_list))
            code, name, is_an = "ALL_LAND", "All analysed AR6 land regions", True
        else:
            sel = rs == r
            n_excl = int((excl_r == r).sum())
            n_reg = int(n_region_cells[r])
            code, name, is_an = ir.LAND.abbrevs[r], ir.LAND.names[r], r in analysed
        n = int(sel.sum())
        row = dict(region=code, region_name=name, analysed=is_an, n_cells_region=n_reg, n_valid=n,
                   coverage_pct=100.0 * n / n_reg if n_reg else np.nan, n_excl_implaus=n_excl)
        if n == 0 or not is_an:
            row.update(mean_abs=np.nan, median_abs=np.nan, iqr_abs=np.nan, mean_lt=np.nan, rel_ratio_pct=np.nan,
                       rel_cellmean_pct=np.nan, rel_cellmedian_pct=np.nan, rel_cell_iqr_pct=np.nan, n_rel_cell=0)
            rows.append(row)
            continue
        xe, le, we = xs[sel], ls[sel], ws[sel]
        mean_abs = np.sum(we * xe) / np.sum(we)
        mean_lt = np.sum(we * le) / np.sum(we)
        s2 = le >= cfg["cell_floor"]
        if s2.any():
            pct = 100.0 * xe[s2] / le[s2]
            rel_mean, rel_med = np.sum(we[s2] * pct) / np.sum(we[s2]), ir.weighted_median(pct, we[s2])
            rel_iqr = ir.weighted_iqr(pct, we[s2])
        else:
            rel_mean = rel_med = rel_iqr = np.nan
        row.update(mean_abs=mean_abs, median_abs=ir.weighted_median(xe, we), iqr_abs=ir.weighted_iqr(xe, we),
                   mean_lt=mean_lt, rel_ratio_pct=100.0 * mean_abs / mean_lt if mean_lt > 0 else np.nan,
                   rel_cellmean_pct=rel_mean, rel_cellmedian_pct=rel_med, rel_cell_iqr_pct=rel_iqr,
                   n_rel_cell=int(s2.sum()))
        rows.append(row)
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default=DEFAULT_DIR, help=f"output dir (also holds {LTMEAN_NAME})")
    a = ap.parse_args()
    os.makedirs(a.dir, exist_ok=True)

    LT = xr.open_dataset(os.path.join(a.dir, LTMEAN_NAME)).load()
    ridx2d = ir.region_index(LT)
    ridx = ridx2d.values.ravel().astype(float)
    w = ir.area_weights_2d(LT).ravel()
    n_region_cells = [int(np.sum(ridx == r)) for r in range(len(ir.LAND))]
    print(f"grid {LT.sizes['lat']}x{LT.sizes['lon']}; cells inside an AR6 land polygon: {int(np.isfinite(ridx).sum())}")

    # regions in which dry events actually occur (>= MIN_FOOTPRINT_CELLS analysed cells, any decade);
    # all other regions (GIC, RAR, EAN, WAN) get no statistics
    analysed = set(ir.analysed_region_numbers())
    fp_flat = ir.analysis_footprint(LT).values.ravel()
    reg_tab = pd.DataFrame(dict(region=list(ir.LAND.abbrevs), region_name=list(ir.LAND.names),
                                n_cells_region=n_region_cells,
                                n_footprint_cells=[int(np.sum(fp_flat & (ridx == r))) for r in range(len(ir.LAND))],
                                analysed=[r in analysed for r in range(len(ir.LAND))]))
    reg_tab.to_csv(os.path.join(a.dir, "regional_analysed_regions.csv"), index=False)
    print(f"analysed regions: {len(analysed)} of {len(ir.LAND)} (>= {ir.MIN_FOOTPRINT_CELLS} analysed cells); "
          f"NOT analysed (no statistics): {list(reg_tab.region[~reg_tab.analysed])}")

    all_rows, qc = [], []
    for var, cfg in VARS.items():
        lt_flat = LT[var].values.ravel().astype(float)
        for phase in PHASES:
            ds = xr.open_dataset(f"{PO}/diff_{var}_{phase}.nc")
            for dec in DECADES:
                da = get_decade_var(ds, f"diff_{var}_{phase}", dec)
                assert da.shape == LT[var].shape and np.array_equal(da["lat"].values, LT["lat"].values) \
                    and np.array_equal(da["lon"].values, LT["lon"].values), "grid mismatch"
                x = da.values.ravel().astype(float) / cfg["div"]
                rows = region_rows(x, lt_flat, w, ridx, var, n_region_cells, analysed)
                for r in rows:
                    r.update(decade=DECADE_LABELS[dec], phase=phase, var=var, units=cfg["units"])
                all_rows += rows

                fin = np.isfinite(x)
                inside = fin & np.isfinite(ridx)
                implaus = inside & (np.abs(x) > cfg["max_abs"]) if cfg["max_abs"] else np.zeros_like(inside)
                valid_ok = inside & ~implaus & np.isfinite(lt_flat)
                in_unanalysed = ~np.isin(ridx, sorted(analysed))
                # exact identity: n_inside_regions = ALL_LAND n_valid (analysed regions only)
                #   + n_valid_in_unanalysed_regions + n_excl_implaus + n_no_longterm_mean
                qc.append(dict(var=var, phase=phase, decade=DECADE_LABELS[dec],
                               n_finite=int(fin.sum()),
                               n_outside_all_regions=int((fin & ~np.isfinite(ridx)).sum()),
                               n_inside_regions=int(inside.sum()),
                               n_valid_in_unanalysed_regions=int((valid_ok & in_unanalysed).sum()),
                               n_excl_implaus=int(implaus.sum()),
                               n_no_longterm_mean=int((inside & ~implaus & ~np.isfinite(lt_flat)).sum())))
            ds.close()

    cols = ["var", "phase", "decade", "region", "region_name", "analysed", "units", "n_cells_region", "n_valid",
            "coverage_pct", "n_excl_implaus", "mean_abs", "median_abs", "iqr_abs", "mean_lt", "rel_ratio_pct",
            "rel_cellmean_pct", "rel_cellmedian_pct", "rel_cell_iqr_pct", "n_rel_cell"]
    df = pd.DataFrame(all_rows)[cols]
    p_long = os.path.join(a.dir, "regional_summary_stats_long.csv")
    df.to_csv(p_long, index=False, float_format="%.6g")

    qcdf = pd.DataFrame(qc)
    qcdf["pct_outside_all_regions"] = 100 * qcdf["n_outside_all_regions"] / qcdf["n_finite"]
    qcdf.to_csv(os.path.join(a.dir, "regional_summary_qc.csv"), index=False, float_format="%.4g")

    # wide table, 2010s: one row per region, regional MEDIAN abs + rel columns for every var x phase
    d10 = df[(df.decade == "2010s") & df.analysed]   # only regions with dry events
    wide = d10.pivot_table(index=["region", "region_name"], columns=["var", "phase"],
                           values=["median_abs", "iqr_abs", "rel_cellmedian_pct", "rel_cell_iqr_pct", "n_valid"],
                           sort=False)
    wide.columns = [f"{v}_{var}_{ph}" for v, var, ph in wide.columns]
    wide = wide.reset_index()
    wide.to_csv(os.path.join(a.dir, "regional_summary_2010s_wide.csv"), index=False, float_format="%.6g")

    # hot-week fraction of dry events (two threshold versions) + the four manuscript tables
    hf = hot_week_frac_by_region(PO, LT["H"], ridx, w, analysed)
    hf.to_csv(os.path.join(a.dir, "regional_hot_week_frac_long.csv"), index=False, float_format="%.6g")
    p_clean = write_clean_tables(a.dir, df, hf)

    print("wrote:", p_long, *p_clean, sep="\n  ")
    print("\nQC -- share of finite composite cells outside every AR6 land polygon (coastal cells):")
    print(qcdf.groupby(["var", "phase"])["pct_outside_all_regions"].agg(["min", "max"]).round(2).to_string())
    print("\nGlobal land (ALL_LAND), mean / median change and relative change (ratio of means | median of per-cell %):")
    g = df[df.region == "ALL_LAND"][["var", "phase", "decade", "n_valid", "mean_abs", "median_abs", "rel_ratio_pct",
                                     "rel_cellmedian_pct", "n_excl_implaus"]]
    print(g.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
