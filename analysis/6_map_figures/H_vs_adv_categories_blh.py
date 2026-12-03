"""
Categorical map + bar chart: where is H, where is advection the larger
contributor to hot-week temperature change (2010s), one set per boundary
layer height (blh).

Same classification, colours and map/bar-chart styling as the H / Adv / Both
figures in manuscript_maps.py, but

  * the H map is chosen by blh (abs_H_contr_10_blh<blh>.nc, written by
    H_advection_contr_2010s.R); the advection map does not depend on blh,
  * all bar charts share ONE y-axis range, so blh values are directly
    comparable.

Classification (per cell, mean over its hot weeks, K/week; dividing both by 7
to get K/day would not change the classes):
    diff = |H - adv| / max(|H|, |adv|)
    3 "Both" : diff <= 0.2
    1 "H"    : else, H > adv
    2 "Adv"  : else, adv >= H
    NaN      : H or adv missing

Usage:  python H_vs_adv_categories_blh.py [blh,blh,...]     (default 1000,1500,2000)
Output: blh_sensitivity/ below CDH_FIG_DIR (analysis/paths.env)
          H_vs_adv_map_<onset|persistence>_blh<blh>.png
          H_vs_adv_bar_<onset|persistence>_blh<blh>.png
          H_vs_adv_category_counts.csv
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib as mpl
import matplotlib.pyplot as plt
import cartopy.crs as ccrs
import cartopy.feature as cfeature
import numpy as np
import pandas as pd
import xarray as xr
from matplotlib.colors import BoundaryNorm, ListedColormap

import cdh_config as cfg   # paths (analysis/paths.env)

PO = cfg.PLOT_DIR
FIG_DIR = os.path.join(cfg.FIG_DIR, "blh_sensitivity")
ADV_PATH = f"{PO}/adv_contr_2010s_daily_abs.nc"   # mean |adv|, gradient halfwidth 1
THRESHOLD = 0.2                                    # "similar size" (as in manuscript_maps.py)
COLORS = ["#EDDA71", "#E18E36", "#7E50AA"]         # H larger, adv larger, similar
LABELS = ["H", "Adv", "Both"]

WEEK_TYPES = {
    "onset":       ("H_contribution_10_onset",       "adv_contr_2010s_daily_abs_onset"),
    "persistence": ("H_contribution_10_persistence", "adv_contr_2010s_daily_abs_persistence"),
}


def classify(H, adv):
    """1 = H larger, 2 = adv larger, 3 = similar, NaN where either is missing."""
    max_val = np.maximum(np.abs(H), np.abs(adv))
    diff = np.abs(H - adv) / (max_val + 1e-10)
    result = xr.where(diff <= THRESHOLD, 3, xr.where(H > adv, 1, 2))
    return xr.where(H.notnull() & adv.notnull(), result, np.nan)


def plot_map(cat, path):
    fig, ax = plt.subplots(1, 1, figsize=(50, 5), subplot_kw={"projection": ccrs.Robinson()})
    ax.add_feature(cfeature.OCEAN, zorder=100, alpha=0.4)
    ax.add_feature(cfeature.LAKES, zorder=100, alpha=0.3)
    ax.add_feature(cfeature.RIVERS, zorder=100, alpha=0.3)
    ax.gridlines(draw_labels=False, linewidth=0.5, color="gray", alpha=0.5, linestyle="--")
    ax.set_extent([-180, 180, -60, 80], crs=ccrs.PlateCarree())

    cmap = ListedColormap(COLORS)
    norm = BoundaryNorm([0.5, 1.5, 2.5, 3.5], cmap.N)
    cat.plot(ax=ax, transform=ccrs.PlateCarree(), cmap=cmap, norm=norm, add_colorbar=False)
    sm = mpl.cm.ScalarMappable(norm=norm, cmap=cmap)
    cbar = plt.colorbar(sm, ax=ax, boundaries=[0.5, 1.5, 2.5, 3.5], ticks=[1, 2, 3], pad=0.02)
    cbar.set_ticklabels(LABELS)
    cbar.ax.tick_params(labelsize=15)

    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print("Saved:", path, flush=True)


def plot_bar(counts, ymax, path):
    fig, ax = plt.subplots(figsize=(6, 5))
    fig.patch.set_alpha(0)
    ax.bar(LABELS, counts, color=COLORS, edgecolor="none")
    ax.set_xlabel(" ", fontsize=35)
    ax.set_ylabel("Frequency", fontsize=35)
    ax.set_ylim(0, ymax * 1.1)
    ax.tick_params(axis="both", labelsize=45)
    ax.ticklabel_format(axis="y", style="scientific", scilimits=(4, 4), useMathText=True)
    ax.yaxis.get_offset_text().set_fontsize(35)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.grid(False)
    ax.patch.set_alpha(0)
    plt.tight_layout()
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print("Saved:", path, flush=True)


def main():
    blhs = [float(x) for x in (sys.argv[1] if len(sys.argv) > 1 else "1000,1500,2000").split(",")]
    os.makedirs(FIG_DIR, exist_ok=True)

    adv_ds = xr.open_dataset(ADV_PATH).load()

    # ---- classify everything first (the bar charts need a common y-range) ----
    cats, rows = {}, []
    for blh in blhs:
        h_path = f"{PO}/abs_H_contr_10_blh{blh:g}.nc"
        if not os.path.exists(h_path):
            sys.exit(f"Missing {h_path} - run H_advection_contr_2010s.R blh={blh:g} first")
        h_ds = xr.open_dataset(h_path).load()
        assert h_ds.lat.shape == adv_ds.lat.shape and h_ds.lon.shape == adv_ds.lon.shape
        assert np.array_equal(h_ds.lat.values, adv_ds.lat.values)
        assert np.array_equal(h_ds.lon.values, adv_ds.lon.values)
        for wt, (h_var, adv_var) in WEEK_TYPES.items():
            cat = classify(h_ds[h_var], adv_ds[adv_var])
            cats[(blh, wt)] = cat
            v = cat.values.flatten()
            v = v[~np.isnan(v)]
            n = [int((v == k).sum()) for k in (1, 2, 3)]
            tot = sum(n)
            rows.append(dict(blh_m=blh, week_type=wt, n_H=n[0], n_adv=n[1], n_both=n[2], n_total=tot,
                             pct_H=100 * n[0] / tot, pct_adv=100 * n[1] / tot, pct_both=100 * n[2] / tot,
                             mean_H_K_week=float(h_ds[h_var].mean()),
                             mean_adv_K_week=float(adv_ds[adv_var].mean())))
            print(f"blh={blh:g} {wt:<12} H {n[0]:>7} ({100*n[0]/tot:4.1f}%)  Adv {n[1]:>7} "
                  f"({100*n[1]/tot:4.1f}%)  Both {n[2]:>7} ({100*n[2]/tot:4.1f}%)", flush=True)
        h_ds.close()

    table = pd.DataFrame(rows)
    csv_path = f"{FIG_DIR}/H_vs_adv_category_counts.csv"
    table.to_csv(csv_path, index=False)
    print("Saved:", csv_path, flush=True)

    ymax = table[["n_H", "n_adv", "n_both"]].values.max()

    # ---- figures -------------------------------------------------------------
    for (blh, wt), cat in cats.items():
        plot_map(cat, f"{FIG_DIR}/H_vs_adv_map_{wt}_blh{blh:g}.png")
        r = table[(table.blh_m == blh) & (table.week_type == wt)].iloc[0]
        plot_bar([r.n_H, r.n_adv, r.n_both], ymax, f"{FIG_DIR}/H_vs_adv_bar_{wt}_blh{blh:g}.png")


if __name__ == "__main__":
    main()
