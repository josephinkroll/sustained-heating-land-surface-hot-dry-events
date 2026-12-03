#!/usr/bin/env python
"""Independent re-computation to verify regional_summary_stats.py.

Different code path on purpose: regionmask.mask_3D (boolean region stack) + xarray .weighted()
with cos(lat) weights, versus the main script's 2-D region index + hand-rolled area sums.
Also brute-force checks of the weighted median and the per-cell % columns on a few regions,
and bookkeeping identities (counts add up).

Run:  python verify_regional_stats.py [--dir DIR]      (exit code 1 if any check fails)
"""
import argparse
import csv
import os
import sys
import numpy as np
import pandas as pd
import xarray as xr

import ipcc_regions as ir
import regional_summary_stats as rss

DEC_CODE = {v: k for k, v in rss.DECADE_LABELS.items()}
fails = []


def bf_wmedian(vals, ws):
    """Brute-force area-weighted median (same definition as ir.weighted_median, written out independently)."""
    order = np.argsort(vals); cw = np.cumsum(ws[order])
    return vals[order][np.searchsorted(cw, cw[-1] / 2)]


def bf_wquantile(vals, ws, q):
    """Independent brute-force area-weighted quantile (no sort/cumsum): the smallest data value v with
    weight(cells <= v) >= q * total weight -- the definition behind ir.weighted_median / ir.weighted_iqr."""
    tot = ws.sum()
    for v in np.unique(vals):
        if ws[vals <= v].sum() >= q * tot:
            return v


def check(name, ok, detail=""):
    print(("PASS  " if ok else "FAIL  ") + name + (f"   {detail}" if detail else ""))
    if not ok:
        fails.append(name)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default=rss.DEFAULT_DIR)
    a = ap.parse_args()
    df = pd.read_csv(os.path.join(a.dir, "regional_summary_stats_long.csv"))
    LT = xr.open_dataset(os.path.join(a.dir, rss.LTMEAN_NAME)).load()

    # --- region list equals the user's earlier AR6 CSV
    codes = [r[0] for r in csv.reader(open(f"{rss.PO}/regional_stats/hot_week_frac_by_region.csv"))][1:]
    check("46 region codes identical (and same order) to hot_week_frac_by_region.csv",
          codes == list(ir.LAND.abbrevs) and df[df.region != "ALL_LAND"].region.nunique() == 46)

    mask3d = ir.LAND.mask_3D(LT["lon"], LT["lat"])             # (region, lat, lon) bool
    w_cos = np.cos(np.deg2rad(LT["lat"]))                      # area ~ cos(lat) on a regular grid
    abbr = list(ir.LAND.abbrevs)

    # --- "analysed" regions: recompute independently from the hot-week-fraction footprint
    hf = xr.open_dataset(f"{rss.PO}/hot_week_frac.nc")
    fp = hf[list(hf.data_vars)[0]].notnull()
    for v in list(hf.data_vars)[1:]:
        fp = fp | hf[v].notnull()
    fp_counts = (mask3d & fp.values).sum(("lat", "lon")).values
    exp_analysed = fp_counts >= ir.MIN_FOOTPRINT_CELLS
    flag = df[df.region != "ALL_LAND"].drop_duplicates("region").set_index("region").loc[abbr, "analysed"].values.astype(bool)
    check(f"'analysed' regions == regions with >= {ir.MIN_FOOTPRINT_CELLS} footprint cells (mask_3D recount)",
          np.array_equal(flag, exp_analysed),
          f"not analysed: {[a_ for a_, f_ in zip(abbr, flag) if not f_]}")
    stat_cols = ["mean_abs", "median_abs", "iqr_abs", "mean_lt", "rel_ratio_pct", "rel_cellmean_pct",
                 "rel_cellmedian_pct", "rel_cell_iqr_pct"]
    un = df[(df.region != "ALL_LAND") & ~df.analysed]
    check("non-analysed regions carry NO statistics (all statistic columns NaN, every field)",
          len(un) > 0 and un[stat_cols].isna().all().all(), f"{un.region.nunique()} regions, {len(un)} rows")
    an = df[(df.region != "ALL_LAND") & df.analysed]
    check("analysed regions have statistics wherever cells are valid",
          an[an.n_valid > 0][stat_cols[:4]].notna().all().all())
    an_nums = [k for k in range(len(abbr)) if exp_analysed[k]]

    worst = dict(mean_abs=0.0, mean_lt=0.0, n_valid=0, all_abs=0.0, all_lt=0.0)
    for (var, phase, dec), g in df.groupby(["var", "phase", "decade"]):
        cfg = rss.VARS[var]
        ds = xr.open_dataset(f"{rss.PO}/diff_{var}_{phase}.nc")
        x = rss.get_decade_var(ds, f"diff_{var}_{phase}", DEC_CODE[dec]) / cfg["div"]
        lt = LT[var]
        valid = x.notnull() & lt.notnull()
        if cfg["max_abs"]:
            valid &= np.abs(x) <= cfg["max_abs"]
        xv, lv = x.where(valid), lt.where(valid)
        m_abs = xv.where(mask3d).weighted(w_cos).mean(("lat", "lon")).values
        m_lt = lv.where(mask3d).weighted(w_cos).mean(("lat", "lon")).values
        n = (valid & mask3d).sum(("lat", "lon")).values
        # pooled ALL_LAND row = all analysed regions together
        pool = mask3d.isel(region=an_nums).any("region")
        p_abs = float(xv.where(pool).weighted(w_cos).mean(("lat", "lon")))
        p_lt = float(lv.where(pool).weighted(w_cos).mean(("lat", "lon")))
        al = g[g.region == "ALL_LAND"].iloc[0]
        worst["all_abs"] = max(worst["all_abs"], abs(al.mean_abs - p_abs))
        worst["all_lt"] = max(worst["all_lt"], abs(al.mean_lt - p_lt))
        g = g[g.region != "ALL_LAND"].set_index("region").loc[abbr]
        has = (n > 0) & g.analysed.values.astype(bool)        # statistics exist only for analysed regions
        worst["mean_abs"] = max(worst["mean_abs"], float(np.nanmax(np.abs(g.mean_abs.values[has] - m_abs[has]))))
        worst["mean_lt"] = max(worst["mean_lt"], float(np.nanmax(np.abs(g.mean_lt.values[has] - m_lt[has]))))
        worst["n_valid"] = max(worst["n_valid"], int(np.max(np.abs(g.n_valid.values - n))))
    check("mean change (abs) matches xarray .weighted() for all 24 fields x analysed regions",
          worst["mean_abs"] < 1e-4, f"max |diff| = {worst['mean_abs']:.2e}")
    check("pooled ALL_LAND mean change / baseline match xarray over the analysed regions",
          worst["all_abs"] < 1e-4 and worst["all_lt"] < 1e-3,
          f"max |diff| change {worst['all_abs']:.2e}, baseline {worst['all_lt']:.2e}")
    check("mean long-term baseline matches xarray .weighted()", worst["mean_lt"] < 1e-3,
          f"max |diff| = {worst['mean_lt']:.2e}")
    check("n_valid matches mask_3D counts", worst["n_valid"] == 0, f"max |diff| = {worst['n_valid']}")

    # --- brute-force check of median / per-cell % columns on 3 regions of one field
    var, phase, dec = "H", "onset", "2010s"
    cfg = rss.VARS[var]
    ds = xr.open_dataset(f"{rss.PO}/diff_{var}_{phase}.nc")
    x = (rss.get_decade_var(ds, f"diff_{var}_{phase}", DEC_CODE[dec]) / cfg["div"]).values
    lt = LT[var].values
    lat = LT["lat"].values
    area = ir.cell_area_km2_by_lat(lat)
    gsel = df[(df["var"] == var) & (df.phase == phase) & (df.decade == dec)].set_index("region")
    for code in ["WNA", "SAH", "NEU"]:
        r = abbr.index(code)
        cells = [(i, j) for i, j in zip(*np.where(mask3d.values[r])) if np.isfinite(x[i, j]) and np.isfinite(lt[i, j])]
        vals = np.array([x[i, j] for i, j in cells]); ws = np.array([area[i] for i, j in cells])
        lts = np.array([lt[i, j] for i, j in cells])
        order = np.argsort(vals); cw = np.cumsum(ws[order])
        med = vals[order][np.searchsorted(cw, cw[-1] / 2)]
        keep = lts >= cfg["cell_floor"]; pct = 100 * vals[keep] / lts[keep]
        row = gsel.loc[code]
        check(f"{code}: n_valid / mean / median / IQR / rel(ratio) / rel(per-cell mean, median, IQR) agree with loop recompute",
              row.n_valid == len(cells) and np.isclose(row.mean_abs, np.sum(ws * vals) / ws.sum(), rtol=1e-5)
              and np.isclose(row.median_abs, med, rtol=1e-5)
              and np.isclose(row.rel_ratio_pct, 100 * (np.sum(ws * vals) / ws.sum()) / (np.sum(ws * lts) / ws.sum()), rtol=1e-5)
              and np.isclose(row.rel_cellmean_pct, np.sum(ws[keep] * pct) / ws[keep].sum(), rtol=1e-5)
              and np.isclose(row.rel_cellmedian_pct, bf_wmedian(pct, ws[keep]), rtol=1e-5)
              and np.isclose(row.iqr_abs, bf_wquantile(vals, ws, 0.75) - bf_wquantile(vals, ws, 0.25), rtol=1e-5)
              and np.isclose(row.rel_cell_iqr_pct, bf_wquantile(pct, ws[keep], 0.75) - bf_wquantile(pct, ws[keep], 0.25),
                             rtol=1e-5),
              f"n={len(cells)} mean={row.mean_abs:.4f} median={row.median_abs:.4f} iqr={row.iqr_abs:.4f}")

    # --- hot-week fraction tables (one per threshold): brute-force weighted median AND IQR per region (mask_3D cells)
    # vs the long table and the 1-decimal CSV text
    hl = pd.read_csv(os.path.join(a.dir, "regional_hot_week_frac_long.csv")).set_index(["threshold", "region", "decade"])
    rows_ok = [abbr[k] for k in an_nums] + ["ALL_LAND"]

    def read_clean(fname):
        with open(os.path.join(a.dir, fname), encoding="utf-8-sig", newline="") as f:
            return list(csv.reader(f))

    for thr, (fname, label) in rss.CLEAN_HOT.items():
        t = read_clean(fname)
        val = {r[0]: r[2:] for r in t[3:]}
        check(f"hot-week table ({thr}): 3 header rows, 2 + 8 columns, banner text, decades, median | IQR",
              len(t[0]) == len(t[1]) == len(t[2]) == 10
              and t[0][2] == f"Percentage of hot weeks during dry events ({label})"
              and t[1][2:] == [c for d in rss.HOT_FRAC_DECADES for c in (d, "")] and t[2][2:] == ["median", "IQR"] * 4,
              f"{t[0][2]!r}")
        check(f"hot-week table ({thr}): rows = the analysed regions (AR6 order) + ALL_LAND", list(val) == rows_ok,
              f"{len(val)} rows")
        hfx = xr.open_dataset(f"{rss.PO}/{rss.HOT_FRAC_NC[thr]}")
        bad = []
        for dec in ["1980s", "2010s"]:
            xx = hfx[f"hot_week_frac_{dec}"].values
            for code in ["WNA", "NEU", "SAH", "ESAF", "ALL_LAND"]:
                sel = mask3d.values[an_nums].any(0) if code == "ALL_LAND" else mask3d.values[abbr.index(code)]
                ii, jj = np.where(sel & np.isfinite(xx))
                xs_, ws_ = xx[ii, jj].astype(float), area[ii]
                m, iq = bf_wquantile(xs_, ws_, 0.5), bf_wquantile(xs_, ws_, 0.75) - bf_wquantile(xs_, ws_, 0.25)
                k = rss.HOT_FRAC_DECADES.index(dec)
                shown = val[code][2 * k:2 * k + 2]
                if not (np.isclose(hl.loc[(thr, code, dec), "median_pct"], m, rtol=1e-5)
                        and np.isclose(hl.loc[(thr, code, dec), "iqr_pct"], iq, rtol=1e-5)
                        and shown == [f"{m:.1f}", f"{iq:.1f}"]):
                    bad.append((dec, code, m, iq, shown))
        check(f"hot-week table ({thr}): weighted median and IQR (4 regions + ALL_LAND, 2 decades) agree with an "
              "independent brute-force recompute, the long table and the 1-decimal CSV text", not bad, str(bad[:3]))
        hx = hl.xs(thr, level="threshold")
        check(f"hot-week table ({thr}): IQR >= 0 and the median lies in [0, 100] for every region/decade",
              bool((hx.iqr_pct.dropna() >= 0).all() and hx.median_pct.dropna().between(0, 100).all()))

    # --- change tables (rel. | abs.) == long table (2010s medians and IQRs), rounded to the table's decimals
    d10 = df[(df.decade == "2010s") & df.analysed].set_index(["region", "var", "phase"])
    for kind, (fname, (c_med, c_iqr), unit, nd) in rss.CLEAN_CHANGE.items():
        t = read_clean(fname)
        grp = [f"{rss.SYM[v]} ({unit[v]})" if unit[v] else rss.SYM[v] for v in rss.TABLE_VARS]
        check(f"{kind}. change table: 3 header rows (Onset | Persistence, variable group with unit, median | IQR)",
              len(t[0]) == len(t[1]) == len(t[2]) == 14 and t[0][2] == "Onset (2010s)" and t[0][8] == "Persistence (2010s)"
              and t[1][2:] == [c for _ in rss.PHASES for g in grp for c in (g, "")]
              and t[2][2:] == ["median", "IQR"] * 6, f"{t[1][2:8]}")
        nbad, nn = 0, 0
        for r in t[3:]:
            i = 2
            for ph in rss.PHASES:
                for v in rss.TABLE_VARS:
                    for col in (c_med, c_iqr):
                        x_ = d10.at[(r[0], v, ph), col]
                        # The long CSV keeps only 6 significant digits (%.6g), so a value sitting on a rounding tie
                        # (e.g. 10.39497 stored as 10.395) may round the other way here than in the writer, which
                        # rounds the full-precision value -> accept the cell if it is within half a rounding step.
                        if not np.isfinite(x_):
                            ok = r[i] == ""
                        else:
                            ok = r[i] != "" and abs(float(r[i]) - x_) <= 0.5 * 10.0 ** -nd[v] + 1e-5 * max(1.0, abs(x_))
                        nbad += (not ok); nn += 1; i += 1
        check(f"{kind}. change table: every cell equals the long-table 2010s value ({c_med} / {c_iqr}) rounded to its "
              "decimals (2; abs. dEF 3) and rows = analysed regions + ALL_LAND",
              nbad == 0 and [r[0] for r in t[3:]] == rows_ok, f"{nn} cells, {nbad} mismatches, {len(t) - 3} rows")
    check("abs./rel. IQR >= 0 in every row of the long table",
          bool((df.iqr_abs.dropna() >= 0).all() and (df.rel_cell_iqr_pct.dropna() >= 0).all()))

    # --- bookkeeping identities
    qc = pd.read_csv(os.path.join(a.dir, "regional_summary_qc.csv"))
    ok_all = True
    for (var, phase, dec), g in df.groupby(["var", "phase", "decade"]):
        reg_sum = g[(g.region != "ALL_LAND") & g.analysed].n_valid.sum()
        un_sum = g[(g.region != "ALL_LAND") & ~g.analysed].n_valid.sum()
        all_land = g[g.region == "ALL_LAND"].n_valid.iloc[0]
        q = qc[(qc["var"] == var) & (qc.phase == phase) & (qc.decade == dec)].iloc[0]
        ok_all &= (reg_sum == all_land) and (un_sum == q.n_valid_in_unanalysed_regions)
        # every finite cell is outside all regions, or inside and either valid (analysed region) /
        # valid but in a non-analysed region / implausible / without baseline
        ok_all &= (q.n_finite == q.n_outside_all_regions + q.n_inside_regions)
        ok_all &= (q.n_inside_regions == all_land + q.n_valid_in_unanalysed_regions + q.n_excl_implaus + q.n_no_longterm_mean)
    check("counts add up for every field (analysed regions sum to ALL_LAND; finite = outside + valid + non-analysed + excluded + no-baseline)", bool(ok_all))

    # --- sanity ranges
    ef = df[df["var"] == "EF"]
    check("EF long-term baseline (region means) within (0, 1)", ef.mean_lt.dropna().between(0, 1).all(),
          f"range {ef.mean_lt.min():.3f}..{ef.mean_lt.max():.3f}")
    check("no coverage_pct above 100", (df.coverage_pct.dropna() <= 100 + 1e-9).all())

    print(f"\n{len(fails)} failed check(s)")
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
