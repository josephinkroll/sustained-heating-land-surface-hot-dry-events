#!/usr/bin/env python
"""Combine the cdo long-term means (weeks 1..2088 = 1980-01-04 .. 2020-01-03, i.e. exactly
the weeks the decade composites diff_*_{onset,persistence}.nc are built from) into ONE file
with the baselines needed for relative changes:

    H     W m-2   long-term mean sensible heat flux (GLEAM v4.2a)
    snr   W m-2   long-term mean net radiation (ERA5; J m-2 day-1 / 86400)
    LE    W m-2   long-term mean latent heat flux (GLEAM ET x 28.36)
    EF    -       long-term EVAPORATIVE FRACTION = LE_mean / (LE_mean + H_mean)

Why EF is built from the ratio of the long-term means and not as timmean(weekly EF):
the weekly EF series (LE/(LE+H)) is unbounded -- where H+LE is ~0 or negative it explodes
(about 10 % of weekly values over the analysis cells lie outside [0, 1], ~1 % have |EF| > 10,
extremes reach 1e7), so a plain time mean is garbage in ~16 % of the analysis cells.

NOTE the source files store their variable under misleading names: both
``wgleam_ef_19802019.nc`` and ``wgleam_le_19802019.nc`` call it ``E`` with the stale label
"Actual evaporation, mm/day".  ``wgleam_le_*`` holds LE in W m-2 (ET x 28.36);
``wgleam_ef_*`` holds EF.  This script reads explicit file paths and sanity-checks ranges.

Variants (--variant)
  nonfrozen (default)  mean over NON-FROZEN weeks only -> ltmean_1980_2019_nonfrozen.nc (the file the regional
                       statistics and manuscript maps read).  Frozen weeks are those the dry/hot-event
                       detection already excludes (weekly_ts/t2m_mean/freeze_mask_filled.nc: 1 = non-frozen,
                       0 = 3-week running-mean t2m <= 3 degC; applied there to t2m_max and soil moisture), so the
                       baseline averages the same kind of weeks the composites sample.  cdo inputs:
                       ltmean/ltmean_{H,LE,netrad}_wk1-2088_nonfrozen.nc, made with
                         cdo timmean -ifthen freeze_mask_filled.nc -seltimestep,1/2088 <weekly file>
                       and ltmean/nonfrozen_share_wk1-2088.nc (cdo timmean freeze_mask_filled.nc = share of
                       non-frozen weeks per cell, stored here as ``nonfrozen_share``).
  allweeks             mean over all 2088 weeks, frozen ones included (first version, superseded; the
                       same numbers as the original ltmean_1980_2019.nc) -> ltmean_1980_2019_allweeks.nc.
                       cdo inputs: ltmean/ltmean_*_wk1-2088.nc
Existing output files are never overwritten by this script's new names; if a file is open elsewhere (e.g. in a
Jupyter kernel) writing to it fails AND truncates it, so give new results a new file name.

Run:  python make_ltmean_1980_2019.py --variant allweeks   (once, keeps the superseded file for comparison)
      python make_ltmean_1980_2019.py                      (nonfrozen)           [--dir DIR]
"""
import argparse
import os
import numpy as np
import xarray as xr

import cdh_config as cfg   # paths (analysis/paths.env)

PO = cfg.PLOT_DIR
DEFAULT_DIR = os.path.join(PO, "regional_stats", "ar6_test")
EF_DENOM_FLOOR = 1.0  # W m-2: EF set to NaN where LE_mean + H_mean < this (ill-defined ratio)


def read2d(path, var):
    da = xr.open_dataset(path)[var]
    if "time" in da.dims:
        da = da.isel(time=0, drop=True)
    return da.astype("float64").load()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default=DEFAULT_DIR)
    ap.add_argument("--variant", choices=["nonfrozen", "allweeks"], default="nonfrozen")
    a = ap.parse_args()
    lt = os.path.join(a.dir, "ltmean")
    nf = a.variant == "nonfrozen"
    suffix = "_nonfrozen" if nf else ""
    out_name = "ltmean_1980_2019_nonfrozen.nc" if nf else "ltmean_1980_2019_allweeks.nc"
    weeks = "non-frozen weeks of steps 1..2088" if nf else "all weeks, steps 1..2088"

    H = read2d(f"{lt}/ltmean_H_wk1-2088{suffix}.nc", "H")
    LE = read2d(f"{lt}/ltmean_LE_wk1-2088{suffix}.nc", "E")          # var is called 'E' but holds LE (W m-2)
    SNR = read2d(f"{lt}/ltmean_netrad_wk1-2088{suffix}.nc", "ssr") / 86400.0  # J m-2 day-1 -> W m-2

    denom = LE + H
    EF = (LE / denom).where(denom >= EF_DENOM_FLOOR)

    out = xr.Dataset(
        {
            "H": H.astype("float32"),
            "snr": SNR.astype("float32"),
            "LE": LE.astype("float32"),
            "EF": EF.astype("float32"),
        }
    )
    out["H"].attrs = dict(long_name="long-term mean sensible heat flux H", units="W m-2",
                          source=f"GLEAM v4.2a, weekly, {weeks}")
    out["snr"].attrs = dict(long_name="long-term mean net radiation", units="W m-2",
                            source=f"ERA5 weekly (J m-2 day-1 / 86400), {weeks}")
    out["LE"].attrs = dict(long_name="long-term mean latent heat flux", units="W m-2",
                           source=f"GLEAM v4.2a ET x 28.36, weekly, {weeks}")
    out["EF"].attrs = dict(long_name="long-term evaporative fraction LE_mean/(LE_mean+H_mean)",
                           units="1", note=f"NaN where LE_mean+H_mean < {EF_DENOM_FLOOR} W m-2")
    if nf:
        out["nonfrozen_share"] = read2d(f"{lt}/nonfrozen_share_wk1-2088.nc", "t2m").astype("float32")
        out["nonfrozen_share"].attrs = dict(long_name="share of weeks (of 2088) that are not frozen", units="1",
                                            source="timmean of weekly_ts/t2m_mean/freeze_mask_filled.nc")
    out.attrs = dict(
        title=f"cDH long-term mean baselines for relative changes, {weeks} (1980-01-04..2020-01-03)",
        history="made by make_ltmean_1980_2019.py (branch ipcc-regions-test)")
    enc = {k: dict(zlib=True, complevel=4) for k in out.data_vars}
    path = os.path.join(a.dir, out_name)
    out.to_netcdf(path, encoding=enc)
    print("wrote", path)

    # ---------------- sanity checks ----------------
    print("\nvalue ranges over all valid cells (min / p1 / median / p99 / max):")
    for k in ["H", "snr", "LE", "EF"]:
        v = out[k].values[np.isfinite(out[k].values)]
        print(f"  {k:4s} n={v.size:7d}  {v.min():9.3f} {np.percentile(v,1):9.3f} {np.median(v):9.3f} {np.percentile(v,99):9.3f} {v.max():9.3f}")

    # cells that matter: those with a composite change
    m = np.isfinite(xr.open_dataset(f"{PO}/diff_H_onset.nc")["diff_H_onset_10"].values)
    print(f"\nover the {m.sum()} cells with diff_H_onset_10:")
    for k in ["H", "snr", "LE", "EF"]:
        v = out[k].values[m]
        extra = f"   share outside [0,1]: {100*np.mean((v<0)|(v>1)):.2f}% (NaN {100*np.mean(~np.isfinite(v)):.2f}%)" if k == "EF" else \
                f"   share NaN: {100*np.mean(~np.isfinite(v)):.2f}%  share <=0: {100*np.nanmean(v<=0):.2f}%"
        print(f"  {k:4s}{extra}")

    if nf:
        # compare with the all-weeks version (frozen weeks included) on the analysis cells
        ref_path = os.path.join(a.dir, "ltmean_1980_2019_allweeks.nc")
        if os.path.exists(ref_path):
            ref = xr.open_dataset(ref_path)
            print("\nnon-frozen vs all-weeks long-term mean, analysis cells (percent change of the baseline: p5 / median / p95):")
            for k in ["H", "snr", "LE", "EF"]:
                r = 100 * (out[k].values[m] / ref[k].values[m] - 1)
                r = r[np.isfinite(r)]
                print(f"  {k:4s} {np.percentile(r,5):8.1f} {np.median(r):8.1f} {np.percentile(r,95):8.1f}")
        else:
            print("\n(run with --variant allweeks first to get the comparison with the all-weeks means)")
        s = out["nonfrozen_share"].values[m]
        s = s[np.isfinite(s)]
        print(f"\nshare of non-frozen weeks on the analysis cells: min {s.min():.2f}  p1 {np.percentile(s,1):.2f}  "
              f"p5 {np.percentile(s,5):.2f}  median {np.median(s):.2f}")


if __name__ == "__main__":
    main()
