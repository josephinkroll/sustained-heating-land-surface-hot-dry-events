#!/usr/bin/env python
"""Long-term means 1980-2019 over non-frozen weeks: the baselines for the relative changes (stage 6).

Combines the four cdo long-term means made by the "Long-term means" block of 1_preprocessing/cdo.sh
(files in <dir>/ltmean/) into one file, <dir>/ltmean_1980_2019_nonfrozen.nc, with the variables

    H                W m-2   sensible heat flux (GLEAM v4.2a)
    snr              W m-2   net radiation (ERA5, converted from J m-2 day-1)
    LE               W m-2   latent heat flux (GLEAM evaporation x 28.36)
    EF               -       evaporative fraction LE / (LE + H) of the long-term means
                             (NaN where LE + H < 1 W m-2)
    nonfrozen_share  -       share of the 2088 weeks that are not frozen

The file is read by regional_summary_stats.py and manuscript_maps.py.

Run:  python make_ltmean_1980_2019.py [--dir DIR]
      (default DIR: <CDH_DATA_DIR>/plotting_output/regional_stats/ar6_test, the default of the other stage-6 scripts)
"""
import argparse
import os
import xarray as xr

import cdh_config as cfg   # paths (analysis/paths.env)

DEFAULT_DIR = os.path.join(cfg.PLOT_DIR, "regional_stats", "ar6_test")
EF_DENOM_FLOOR = 1.0  # W m-2: EF is set to NaN where LE + H is below this
WEEKS = "non-frozen weeks of steps 1..2088"


def read2d(path, var):
    """2-D field (first time step) as float64."""
    da = xr.open_dataset(path)[var]
    if "time" in da.dims:
        da = da.isel(time=0, drop=True)
    return da.astype("float64").load()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default=DEFAULT_DIR)
    a = ap.parse_args()
    lt = os.path.join(a.dir, "ltmean")

    # inputs: the cdo long-term means
    H = read2d(f"{lt}/ltmean_H_wk1-2088_nonfrozen.nc", "H")
    LE = read2d(f"{lt}/ltmean_LE_wk1-2088_nonfrozen.nc", "E")                    # LE in W m-2
    SNR = read2d(f"{lt}/ltmean_netrad_wk1-2088_nonfrozen.nc", "ssr") / 86400.0   # J m-2 day-1 -> W m-2
    share = read2d(f"{lt}/nonfrozen_share_wk1-2088.nc", "t2m")

    # evaporative fraction of the long-term means
    denom = LE + H
    EF = (LE / denom).where(denom >= EF_DENOM_FLOOR)

    # output file
    out = xr.Dataset({"H": H.astype("float32"), "snr": SNR.astype("float32"),
                      "LE": LE.astype("float32"), "EF": EF.astype("float32"),
                      "nonfrozen_share": share.astype("float32")})
    out["H"].attrs = dict(long_name="long-term mean sensible heat flux H", units="W m-2",
                          source=f"GLEAM v4.2a, weekly, {WEEKS}")
    out["snr"].attrs = dict(long_name="long-term mean net radiation", units="W m-2",
                            source=f"ERA5 weekly (J m-2 day-1 / 86400), {WEEKS}")
    out["LE"].attrs = dict(long_name="long-term mean latent heat flux", units="W m-2",
                           source=f"GLEAM v4.2a ET x 28.36, weekly, {WEEKS}")
    out["EF"].attrs = dict(long_name="long-term evaporative fraction LE_mean/(LE_mean+H_mean)",
                           units="1", note=f"NaN where LE_mean+H_mean < {EF_DENOM_FLOOR} W m-2")
    out["nonfrozen_share"].attrs = dict(long_name="share of weeks (of 2088) that are not frozen", units="1",
                                        source="timmean of weekly_ts/t2m_mean/freeze_mask_filled.nc")
    out.attrs = dict(
        title=f"cDH long-term mean baselines for relative changes, {WEEKS} (1980-01-04..2020-01-03)",
        history="made by make_ltmean_1980_2019.py")
    path = os.path.join(a.dir, "ltmean_1980_2019_nonfrozen.nc")
    out.to_netcdf(path, encoding={k: dict(zlib=True, complevel=4) for k in out.data_vars})
    print("wrote", path)


if __name__ == "__main__":
    main()
