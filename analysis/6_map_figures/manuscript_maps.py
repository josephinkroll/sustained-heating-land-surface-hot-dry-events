# %% [markdown]
# # Manuscript maps with IPCC AR6 regions
# Every map, histogram and bar chart of the manuscript (main text + appendix).
# The base-map block shared by all maps (ocean/lakes/rivers, gridlines, extent, IPCC regions) is the
# function `base_map()`, and the two map types have one function each:
#   plot_continuous_map()  -- variable on a continuous colour scale
#   plot_categorical_map() -- classes (H / Adv / Both, driver of dH, ...)
# Run from this folder (needs ipcc_regions.py and cdh_config.py next to it; all paths come from analysis/paths.env).
# Figures are saved to FIGDIR/main and FIGDIR/appendix.
#
# MAIN TEXT
#   1. fraction of hot weeks during dry periods, 1980s-2010s (maps + histograms)
#   2. H / Adv / Both as dominant temperature flux, 2010s onset + persistence
#   3. absolute change in H, snr, EF, 2010s onset + persistence (maps + histograms)
# APPENDIX
#   4. fraction of hot weeks during dry periods, decade-based percentile thresholds, 1980s-2010s
#   5. long-term dryness index (map + histogram), plant functional types
#   6. median temperature change by H (blh 1500 m, plus 1000 m / 2000 m sensitivity) and Adv, 2010s onset + persistence;
#      H / Adv / Both categorical maps for blh 1000 m and 2000 m; bar charts (grid cells per class) for blh 1000, 1500 (main)
#      and 2000 m on one common y-axis
#   7. similarity of changes in H with changes in EF and snr (driver of dH), 2010s onset + persistence (maps + bar charts)
#   8. median week-to-week changes in SM, t2m, tcc, et, stru, ssrd, 2010s onset + persistence (maps + histograms)
#   9. relative change in H, snr, EF (% of long-term mean), 2010s onset + persistence

# %%
import os
import numpy as np
import xarray as xr
import matplotlib.pyplot as plt #for plotting
import cartopy.crs as ccrs #for map projection
import cartopy.feature as cfeature
import matplotlib.colors as mcolors
from matplotlib.colors import ListedColormap, BoundaryNorm
from cmcrameri import cm
import matplotlib as mpl
import matplotlib.patches as mpatches

# IPCC AR6 land-region overlay (ipcc_regions.py next to this script; needs `regionmask`)
import ipcc_regions
from ipcc_regions import add_ipcc_regions
ipcc_regions.SHOW = True   # set to False to switch all IPCC region outlines off

# paths (analysis/paths.env)
import cdh_config as cfg

# %%
PO = cfg.PLOT_DIR
FIGDIR = os.path.join(cfg.FIG_DIR, "manuscript_maps")
os.makedirs(f"{FIGDIR}/main", exist_ok=True)
os.makedirs(f"{FIGDIR}/appendix", exist_ok=True)

hot_frac = xr.open_dataset(f"{PO}/hot_week_frac.nc")

# Do not show data in IPCC regions without dry events (GIC, RAR, EAN, WAN; see ipcc_regions.MIN_FOOTPRINT_CELLS).
# show_mask is True everywhere else (all input files share the grid of hot_week_frac.nc).
MASK_REGIONS_WITHOUT_DRY_EVENTS = True
show_mask = ipcc_regions.regions_shown_mask(hot_frac)
if not MASK_REGIONS_WITHOUT_DRY_EVENTS:
    show_mask = np.ones_like(show_mask)

# %% [markdown]
# ## Map functions

# %%
def base_map():
    """Empty world map (Robinson): ocean/lakes/rivers overlay, gridlines, extent and the IPCC AR6 regions."""
    fig, ax = plt.subplots(1, 1, figsize=(50, 5), subplot_kw={'projection': ccrs.Robinson()}) #add cartopy projection

    #to add oceans
    ax.add_feature(cfeature.OCEAN, zorder=100, alpha=0.4)
    ax.add_feature(cfeature.LAKES, zorder=100, alpha=0.3)
    ax.add_feature(cfeature.RIVERS, zorder=100, alpha=0.3)

    #to add gridlines
    ax.set_axisbelow(True)
    ax.gridlines(draw_labels=False, linewidth=0.5, color='gray', alpha=0.5, linestyle='--')
    #set extent of the map
    ax.set_extent([-180, 180, -60, 80], crs=ccrs.PlateCarree())

    #to add the IPCC AR6 regions (outlines + abbreviations)
    add_ipcc_regions(ax)
    return fig, ax


def plot_continuous_map(data, cmap, vmin, vmax, label, fname, cbar_kwargs=None, labelsize=15):
    """Map of one variable on a continuous colour scale.
    label = colorbar label, fname = file name below FIGDIR (without .png),
    cbar_kwargs = changes to the colorbar, e.g. {'pad': 0.03, 'location': 'bottom'}; labelsize = colorbar font size."""
    fig, ax = base_map()

    #plotting the data
    cbar_kwargs = {'label': ' ', 'pad': 0.01, **(cbar_kwargs or {})}
    p = data.where(show_mask).plot(ax=ax, transform=ccrs.PlateCarree(), cmap=cmap, cbar_kwargs=cbar_kwargs, vmin=vmin, vmax=vmax)
    p.colorbar.ax.tick_params(labelsize=labelsize)
    p.colorbar.set_label(label, fontsize=labelsize)

    fig.savefig(f'{FIGDIR}/{fname}.png', dpi=100, bbox_inches='tight')
    plt.show()
    plt.close(fig)


def plot_categorical_map(data, colors, boundaries, ticks, ticklabels, fname, cbar_label=None):
    """Map of classes. colors = one colour per class, boundaries = class edges (len(colors) + 1),
    ticks = class codes (colorbar positions), ticklabels = class names."""
    fig, ax = base_map()

    cmap = ListedColormap(colors)
    norm = BoundaryNorm(boundaries, cmap.N)

    #plotting the data
    data.where(show_mask).plot(ax=ax, transform=ccrs.PlateCarree(), cmap=cmap, norm=norm, add_colorbar=False)
    sm = mpl.cm.ScalarMappable(norm=norm, cmap=cmap)
    cbar = plt.colorbar(sm, ax=ax, boundaries=boundaries, ticks=ticks, pad=0.02)
    cbar.set_ticklabels(ticklabels)
    cbar.ax.tick_params(labelsize=15)
    if cbar_label:
        cbar.set_label(cbar_label, fontsize=15)

    fig.savefig(f'{FIGDIR}/{fname}.png', dpi=100, bbox_inches='tight')
    plt.show()
    plt.close(fig)


# %% [markdown]
# ## Data used by several figures

# %%
# change in H, snr, EF at hot-week onset / persistence (2010s = '_10')
diff_H_onset = xr.open_dataset(f"{PO}/diff_H_onset.nc")
diff_H_persistence = xr.open_dataset(f"{PO}/diff_H_persistence.nc")

diff_snr_onset = xr.open_dataset(f"{PO}/diff_snr_onset.nc") #in J/m2d --> needs to be converted to W/m2
diff_snr_persistence = xr.open_dataset(f"{PO}/diff_snr_persistence.nc")
diff_snr_onset = diff_snr_onset / (24 * 3600) # Convert from J/m2d to W/m2
diff_snr_persistence = diff_snr_persistence / (24 * 3600)

diff_EF_onset = xr.open_dataset(f"{PO}/diff_EF_onset.nc")
diff_EF_persistence = xr.open_dataset(f"{PO}/diff_EF_persistence.nc")

# %% [markdown]
# # MAIN TEXT

# %% [markdown]
# ## 1. Fraction of hot weeks during dry periods, 1980s - 2010s

# %%
for decade in ['1980s', '1990s', '2000s', '2010s']:
    plot_continuous_map(hot_frac[f'hot_week_frac_{decade}'], cm.lajolla_r, 0, 100,
                        'Fraction of hot weeks during dry periods', f'main/hot_week_frac_{decade}')

# %% [markdown]
# ## 2. H / Adv / Both as dominant temperature flux, 2010s onset + persistence

# %%
dT_dt_abs_H = xr.open_dataset(f"{PO}/abs_H_contr_10_blh1500.nc")
dT_dt_abs_advective = xr.open_dataset(f"{PO}/adv_contr_2010s_daily_abs.nc")

dT_dt_abs_H = dT_dt_abs_H / 7
dT_dt_abs_advective = dT_dt_abs_advective / 7

# %%
# Define threshold for "similar size" (e.g., within 20% of each other)
threshold = 0.2

# Compare H vs advection contribution for the 2010s only
H_data = dT_dt_abs_H['H_contribution_10_onset']
adv_data = dT_dt_abs_advective['adv_contr_2010s_daily_abs_onset']

# Calculate relative difference
max_val = np.maximum(np.abs(H_data), np.abs(adv_data))
diff = np.abs(H_data - adv_data) / (max_val + 1e-10)  # avoid division by zero

# Assign comparison values: 1=H larger, 2=adv larger, 3=similar
result = xr.where(diff <= threshold, 3,  # similar size
                 xr.where(H_data > adv_data, 1, 2))  # 1 if H larger, 2 if adv larger

# Set to NaN where either dataset has missing data
result = xr.where(H_data.notnull() & adv_data.notnull(), result, np.nan)

comparison = xr.Dataset({'comparison_10': result})

# %%
# Define threshold for "similar size" (e.g., within 20% of each other)
threshold = 0.2

# Compare H vs advection contribution for the 2010s persistence only
H_data = dT_dt_abs_H['H_contribution_10_persistence']
adv_data = dT_dt_abs_advective['adv_contr_2010s_daily_abs_persistence']

# Calculate relative difference
max_val = np.maximum(np.abs(H_data), np.abs(adv_data))
diff = np.abs(H_data - adv_data) / (max_val + 1e-10)  # avoid division by zero

# Assign comparison values: 1=H larger, 2=adv larger, 3=similar
result = xr.where(diff <= threshold, 3,  # similar size
                 xr.where(H_data > adv_data, 1, 2))  # 1 if H larger, 2 if adv larger

# Set to NaN where either dataset has missing data
result = xr.where(H_data.notnull() & adv_data.notnull(), result, np.nan)

comparison_persistence = xr.Dataset({'comparison_10_persistence': result})

# %%
H_adv_colors = ["#EDDA71", "#E18E36", "#7E50AA"]

plot_categorical_map(comparison['comparison_10'], H_adv_colors, [0.5, 1.5, 2.5, 3.5], [1, 2, 3],
                     ['H', 'Adv', 'Both'], 'main/H_vs_adv_onset_2010s')

plot_categorical_map(comparison_persistence['comparison_10_persistence'], H_adv_colors, [0.5, 1.5, 2.5, 3.5], [1, 2, 3],
                     ['H', 'Adv', 'Both'], 'main/H_vs_adv_persistence_2010s')

# %% [markdown]
# ## 3. Absolute change in H, snr, EF, 2010s onset + persistence

# %%
plot_continuous_map(diff_H_onset['diff_H_onset_10'], cm.bam_r, -50, 50,
                    '$\\Delta$H in W/m2', 'main/abs_change_H_onset_2010s')
plot_continuous_map(diff_H_persistence['diff_H_persistence_10'], cm.bam_r, -50, 50,
                    '$\\Delta$H in W/m2', 'main/abs_change_H_persistence_2010s')

# %%
plot_continuous_map(diff_snr_onset['diff_snr_onset_10'], cm.bam_r, -50, 50,
                    '$\\Delta$snr in W/m2', 'main/abs_change_snr_onset_2010s')
plot_continuous_map(diff_snr_persistence['diff_snr_persistence_10'], cm.bam_r, -50, 50,
                    '$\\Delta$snr in W/m2', 'main/abs_change_snr_persistence_2010s')

# %%
plot_continuous_map(diff_EF_onset['diff_EF_onset_10'], cm.bam, -0.3, 0.3,
                    '$\\Delta$ EF', 'main/abs_change_EF_onset_2010s')
plot_continuous_map(diff_EF_persistence['diff_EF_persistence_10'], cm.bam, -0.3, 0.3,
                    '$\\Delta$ EF', 'main/abs_change_EF_persistence_2010s')

# %% [markdown]
# ### Histograms of the absolute changes

# %%
# ---- Area weighting for histogram medians (not the bar counts) ----
# Grid-cell area shrinks with latitude on this project's fixed 0.25 deg lat/lon grid, so a plain
# np.median() over raw grid cells is skewed by high-latitude cells. The histograms keep plotting
# raw grid-cell-count bars (that IS what a frequency histogram is), but their median line is an
# area-weighted median (weighted_median() below).
EARTH_R_KM = 6371.0

def cell_area_km2_by_lat(lat_deg, dlat_deg=0.25, dlon_deg=0.25):
    """km^2 area of a regular lat/lon grid cell, by latitude (same at every longitude)."""
    lat_rad = np.deg2rad(lat_deg)
    dlat_rad = np.deg2rad(dlat_deg)
    dlon_rad = np.deg2rad(dlon_deg)
    return (EARTH_R_KM ** 2) * dlon_rad * (
        np.sin(lat_rad + dlat_rad / 2) - np.sin(lat_rad - dlat_rad / 2)
    )

def area_weights_for(data_array):
    """Per-cell area weights (km^2), broadcast to data_array's (lat, lon) shape and
    flattened in the same row-major order as data_array.values.flatten()."""
    area_by_lat = cell_area_km2_by_lat(data_array['lat'].values)
    return np.broadcast_to(area_by_lat[:, None], data_array.shape).flatten()

def weighted_median(values, weights):
    """Area-weighted median: the value at which the cumulative weight reaches half of the total weight."""
    order = np.argsort(values)
    values = values[order]
    weights = weights[order]
    cum_weights = np.cumsum(weights)
    cutoff = cum_weights[-1] / 2.0
    return values[np.searchsorted(cum_weights, cutoff)]

# %%
# Histograms of the absolute changes in snr, EF and H (2010s only)
# (hist_bins(): 30 equal bins over the colour range of the maps).
# Bars are coloured with the colormap of the matching map, median line = area-weighted median.
variables_2010s = [
    ('diff_snr_onset_10', diff_snr_onset, cm.bam_r),
    ('diff_snr_persistence_10', diff_snr_persistence, cm.bam_r),
    ('diff_EF_onset_10', diff_EF_onset, cm.bam),
    ('diff_EF_persistence_10', diff_EF_persistence, cm.bam),
    ('diff_H_onset_10', diff_H_onset, cm.bam_r),
    ('diff_H_persistence_10', diff_H_persistence, cm.bam_r),
]

# Bin range per variable type (same as the colour range of the maps)
bin_configs = {
    'diff_snr': (-50, 50),
    'diff_EF': (-0.3, 0.3),
    'diff_H': (-50, 50),
}
n_bins = 30

def hist_bins(var_name):
    var_type = '_'.join(var_name.split('_')[:-2])
    var_min, var_max = bin_configs[var_type]
    return var_min, var_max, np.linspace(var_min, var_max, n_bins + 1)

# First pass: determine max frequency across all variables (common y-axis)
max_frequency = 0
for var_name, dataset, cmap in variables_2010s:
    var_min, var_max, bins = hist_bins(var_name)
    data = dataset[var_name].values.flatten()
    data = data[~np.isnan(data)]
    counts, _ = np.histogram(data, bins=bins)
    max_frequency = max(max_frequency, counts.max())

# Create figure with 2 rows, 3 columns
fig, axes = plt.subplots(2, 3, figsize=(18, 10))
axes = axes.flatten()

fig.patch.set_alpha(0)

for idx, (var_name, dataset, cmap) in enumerate(variables_2010s):
    var_min, var_max, bins = hist_bins(var_name)

    raw = dataset[var_name].values.flatten()
    valid = ~np.isnan(raw)
    data = raw[valid]
    weights = area_weights_for(dataset[var_name])[valid]

    # Plot histogram
    n, bins_out, patches = axes[idx].hist(data, bins=bins, edgecolor='none', alpha=0.75)

    # Color bars according to colormap
    bin_centers = (bins_out[:-1] + bins_out[1:]) / 2
    normalized = (bin_centers - var_min) / (var_max - var_min)

    for patch, norm_val in zip(patches, normalized):
        patch.set_facecolor(cmap(norm_val))

    # Add median line and text -- area-weighted
    median = weighted_median(data, weights)
    axes[idx].plot([median, median], [0, max_frequency * 0.95], color='black', linewidth=1.5)
    axes[idx].text(median, max_frequency * 1.05, f'{median:.2f}',
                   ha='center', va='bottom', fontsize=35)

    # Labels and formatting
    axes[idx].set_ylabel('Frequency', fontsize=35)
    axes[idx].set_ylim(0, max_frequency * 1.15)

    axes[idx].locator_params(axis='x', nbins=4)
    axes[idx].locator_params(axis='y', nbins=4)
    axes[idx].tick_params(axis='both', labelsize=35)
    axes[idx].ticklabel_format(axis='y', style='scientific', scilimits=(4,4), useMathText=True)
    axes[idx].yaxis.get_offset_text().set_fontsize(35)

    for spine in axes[idx].spines.values():
        spine.set_visible(False)

    axes[idx].grid(False)
    axes[idx].patch.set_alpha(0)

plt.tight_layout()
fig.savefig(f'{FIGDIR}/main/histograms_abs_change_2010s.png', dpi=100, bbox_inches='tight')
plt.show()
plt.close(fig)

# %% [markdown]
# ### Histograms of the hot-week fraction, 1980s - 2010s (belongs to section 1)

# %%
# Histogram of the per-cell hot-week fraction (40-year percentile thresholds), one panel per decade:
# one bin width and one y-axis range for all decades, bars coloured with the colormap of the section-1
# maps, median line = area-weighted median (helpers from the histogram cell above).
def plot_hot_week_frac_histograms(fname):
    variables = list(hot_frac.data_vars.keys())
    n_vars = len(variables)
    n_cols = (n_vars + 1) // 2  # 2 rows
    cmap = cm.lajolla_r

    # one bin width for all decades (30 bins over the overall range)
    all_data = np.concatenate([hot_frac[var].values.flatten() for var in variables])
    all_data = all_data[~np.isnan(all_data)]
    bin_width = (all_data.max() - all_data.min()) / 30

    def decade_bins(data):
        n_bins_var = int(np.ceil((data.max() - data.min()) / bin_width))
        return np.linspace(data.min(), data.max(), n_bins_var + 1)

    # first pass: common y-axis
    max_frequency = 0
    for var in variables:
        data = hot_frac[var].values.flatten()
        data = data[~np.isnan(data)]
        counts, _ = np.histogram(data, bins=decade_bins(data))
        max_frequency = max(max_frequency, counts.max())

    fig, axes = plt.subplots(2, n_cols, figsize=(6 * n_cols, 10))
    axes = axes.flatten()
    fig.patch.set_alpha(0)

    for idx, var in enumerate(variables):
        raw = hot_frac[var].values.flatten()
        valid = ~np.isnan(raw)
        data = raw[valid]
        weights = area_weights_for(hot_frac[var])[valid]
        var_min, var_max = data.min(), data.max()

        n, bins_out, patches = axes[idx].hist(data, bins=decade_bins(data), edgecolor='none', alpha=0.75)

        # colour each bar by its bin value
        bin_centers = (bins_out[:-1] + bins_out[1:]) / 2
        normalized = (bin_centers - var_min) / (var_max - var_min) if var_max > var_min else np.full_like(bin_centers, 0.5)
        for patch, norm_val in zip(patches, normalized):
            patch.set_facecolor(cmap(norm_val))

        # median line (shortened to avoid overlapping with the text) and value -- area-weighted
        median = weighted_median(data, weights)
        axes[idx].plot([median, median], [0, max_frequency * 0.95], color='black', linewidth=1.5)
        axes[idx].text(75, 4e4, f'{median:.1f}', ha='center', va='bottom', fontsize=45)

        axes[idx].set_xlabel('Fraction (%)', fontsize=35)
        axes[idx].set_ylabel('Frequency', fontsize=35)
        axes[idx].set_ylim(0, max_frequency * 1.1)

        axes[idx].locator_params(axis='x', nbins=4)
        axes[idx].locator_params(axis='y', nbins=4)
        axes[idx].tick_params(axis='both', labelsize=45, width=2, length=10)
        axes[idx].ticklabel_format(axis='y', style='scientific', scilimits=(4, 4), useMathText=True)
        axes[idx].yaxis.get_offset_text().set_fontsize(35)

        for spine in axes[idx].spines.values():
            spine.set_visible(False)

        axes[idx].grid(False)
        axes[idx].patch.set_alpha(0)

    # hide extra subplots if odd number of decades
    for idx in range(n_vars, len(axes)):
        axes[idx].set_visible(False)

    plt.tight_layout()
    fig.savefig(f'{FIGDIR}/{fname}.png', dpi=100, bbox_inches='tight')
    plt.show()
    plt.close(fig)

plot_hot_week_frac_histograms('main/histograms_hot_week_frac')

# %% [markdown]
# # APPENDIX

# %% [markdown]
# ## 4. Fraction of hot weeks during dry periods, decade-based percentile thresholds, 1980s - 2010s

# %%
hot_frac_dec = xr.open_dataset(f"{PO}/hot_week_frac_decadal.nc")

for decade in ['1980s', '1990s', '2000s', '2010s']:
    plot_continuous_map(hot_frac_dec[f'hot_week_frac_{decade}'], cm.lajolla_r, 0, 100,
                        'Fraction of hot weeks during dry periods', f'appendix/hot_week_frac_decadal_thresholds_{decade}')

# %% [markdown]
# ## 5. Long-term dryness index and plant functional types

# %%
# ---- Grid cells "considered in the analysis" (used to mask the 2 maps below) ----
# A cell is "at least once considered in the analysis" if it has a valid hot_week_frac in ANY of the four decades.
analysis_mask = xr.zeros_like(hot_frac['hot_week_frac_1980s'], dtype=bool)
for var in hot_frac.data_vars:
    analysis_mask = analysis_mask | hot_frac[var].notnull()

# %%
# ---- Long-term dryness classes (0-0.7, 0.7-1.2, 1.2-2, 2-8) ----
# DI_19802019.nc stores cdo div(timmean(net_rad), timmean(precip)) under the
# variable name "ssr"; dividing by rho_Lv (water density x latent heat of
# vaporization) turns it into the dimensionless, Budyko-type dryness ratio
# used throughout this project. Negative values are precip-sign artifacts and values
# >= 8 fall outside the last class -- both are dropped.
rho_Lv = 2.45e9  # J/m^3 (water density x latent heat of vaporization)

dryness = xr.open_dataset(cfg.DRYNESS_FILE)['ssr']
dryness = dryness.isel(time=0, drop=True) / rho_Lv
dryness = dryness.where((dryness >= 0) & (dryness < 8) & analysis_mask)

dryness_breaks = [0, 0.7, 1.2, 2, 8]

# Discrete palette sampled from cmcrameri's roma_r: blue/cyan for the
# wettest (low-dryness) classes, through pale green, into gold and orange
# for the driest ones.
dryness_cmap = ListedColormap(cm.roma_r(np.linspace(0, 1, len(dryness_breaks) - 1)))
dryness_norm = BoundaryNorm(dryness_breaks, dryness_cmap.N)

fig, ax = base_map()

#plotting the data
dryness.where(show_mask).plot(ax=ax, transform=ccrs.PlateCarree(), cmap=dryness_cmap, norm=dryness_norm, add_colorbar=False)
sm = mpl.cm.ScalarMappable(norm=dryness_norm, cmap=dryness_cmap)
cbar = plt.colorbar(sm, ax=ax, boundaries=dryness_breaks, spacing='uniform', pad=0.02, orientation='horizontal')
cbar.set_ticks(dryness_breaks)
cbar.ax.tick_params(labelsize=15)
cbar.set_label("Long-term dryness", fontsize=15)

fig.savefig(f'{FIGDIR}/appendix/dryness_longterm.png', dpi=100, bbox_inches='tight')
plt.show()
plt.close(fig)

# %%
# Histogram of the long-term dryness index (number of grid cells per 0.1 bin, 0-8), bars coloured by dryness class
# with the palette and class limits of the map above (dryness, dryness_cmap).
def plot_dryness_histogram(fname):
    DI_hist, DI_bin_edges = np.histogram(dryness.values.flatten(), bins=np.arange(0.0, 8, 0.1))

    # colour of each bin = colour of its dryness class (class limits 0.7, 1.2, 2.0)
    class_colors = [dryness_cmap(0.0), dryness_cmap(0.25), dryness_cmap(0.5), dryness_cmap(1.0)]
    colors = [class_colors[np.searchsorted([0.7, 1.2, 2.0], bin_edge, side='right')] for bin_edge in DI_bin_edges]

    fig, ax = plt.subplots()
    ax.bar(DI_bin_edges[:-1], DI_hist, width=np.diff(DI_bin_edges), color=colors[:-1], edgecolor='none')

    ax.tick_params(axis='both', which='major', labelsize=15)
    ax.set_ylabel('Frequency', fontsize=15)
    # remove outer plot lines
    for spine in ax.spines.values():
        spine.set_visible(False)

    fig.savefig(f'{FIGDIR}/{fname}.png', dpi=100, bbox_inches='tight')
    plt.show()
    plt.close(fig)

plot_dryness_histogram('appendix/dryness_histogram')

# %%
# ---- PFT (Plant Functional Type) grouping scheme used in this project ----
# Long-term (1992-2022) mean fractional cover per band of the ESA-CCI raster, grouped into 7
# classes (Needleleaf/Broadleaf x Deciduous/Evergreen forest, Crops,
# Grasses, Other Short Vegetation), then a per-cell dominant-class argmax
# with a "Mixed / Co-dominant" catch-all when the top-2 vegetated fractions
# are within close_margin of each other.
# NA in this product means "0% cover of this class", not missing data, so
# it is filled with 0 PER BAND before averaging across years.
pft = xr.open_dataset(cfg.PFT_FILE)

all_pft_vars = ["Bare_soil", "Built", "Managed_grasses", "Natural_grasses", "Snow_ice",
                "Water", "BD_trees", "BE_trees", "ND_trees", "NE_trees",
                "BD_shrubs", "BE_shrubs", "ND_shrubs", "NE_shrubs"]
mean_pft = {v: pft[v].fillna(0).mean(dim='time').values for v in all_pft_vars}

veg_names = ["Needleleaf Deciduous Forest", "Needleleaf Evergreen Forest",
             "Broadleaf Deciduous Forest", "Broadleaf Evergreen Forest",
             "Crops", "Grasses", "Other Short Vegetation"]
veg_stack = np.stack([
    mean_pft["ND_trees"], mean_pft["NE_trees"],
    mean_pft["BD_trees"], mean_pft["BE_trees"],
    mean_pft["Managed_grasses"], mean_pft["Natural_grasses"],
    mean_pft["BD_shrubs"] + mean_pft["BE_shrubs"] + mean_pft["ND_shrubs"] + mean_pft["NE_shrubs"],
], axis=-1)  # lat, lon, 7

nonveg_names = ["Bare_soil", "Built", "Snow_ice", "Water"]
nonveg_stack = np.stack([mean_pft[v] for v in nonveg_names], axis=-1)  # lat, lon, 4
full_stack = np.concatenate([veg_stack, nonveg_stack], axis=-1)  # lat, lon, 11

close_margin = 0.05

def rank1(m):
    idx1 = np.argmax(m, axis=-1)
    val1 = np.take_along_axis(m, idx1[..., None], axis=-1)[..., 0]
    m2 = m.copy()
    np.put_along_axis(m2, idx1[..., None], -np.inf, axis=-1)
    idx2 = np.argmax(m2, axis=-1)
    val2 = np.take_along_axis(m2, idx2[..., None], axis=-1)[..., 0]
    return idx1, val1, idx2, val2

all_na = np.all(np.isnan(full_stack), axis=-1)
full_filled = np.where(np.isnan(full_stack), -1, full_stack)  # fractions are >=0, so -1 ranks below any real value
veg_filled = full_filled[..., :7]

idx1_all, _, _, _ = rank1(full_filled)
idx1_veg, val1_veg, idx2_veg, val2_veg = rank1(veg_filled)

is_veg_dominant = idx1_all <= 6   # columns 0-6 are the 7 vegetated classes
margin_veg = val1_veg - val2_veg
is_close = is_veg_dominant & ~all_na & (margin_veg < close_margin)

pft_levels = veg_names + ["Mixed / Co-dominant"]
pft_idx = np.full(full_stack.shape[:2], np.nan)
assign_veg = is_veg_dominant & ~all_na & ~is_close
pft_idx[assign_veg] = idx1_veg[assign_veg]
pft_idx[is_veg_dominant & ~all_na & is_close] = 7  # "Mixed / Co-dominant"

pft_template = pft["Bare_soil"].isel(time=0, drop=True)
pft_class = xr.DataArray(pft_idx, coords=pft_template.coords, dims=pft_template.dims)
pft_class = pft_class.where(analysis_mask)

# 7 categorical colors from cmcrameri's batlowS, plus a neutral grey for the
# ambiguous "Mixed / Co-dominant" catch-all.
pft_colors = [mcolors.to_hex(cm.batlowS(i)) for i in range(7)] + ["#838383"]
pft_cmap = ListedColormap(pft_colors)
pft_norm = BoundaryNorm([i - 0.5 for i in range(len(pft_levels) + 1)], pft_cmap.N)

fig, ax = base_map()

#plotting the data
pft_class.where(show_mask).plot(ax=ax, transform=ccrs.PlateCarree(), cmap=pft_cmap, norm=pft_norm, add_colorbar=False)
handles = [mpatches.Patch(color=pft_colors[i], label=pft_levels[i]) for i in range(len(pft_levels))]
ax.legend(handles=handles, loc='center left', bbox_to_anchor=(1.01, 0.5),
          fontsize=13, frameon=False, handlelength=1.2, handleheight=1.2)

fig.savefig(f'{FIGDIR}/appendix/pft.png', dpi=100, bbox_inches='tight')
plt.show()
plt.close(fig)

# %% [markdown]
# ## 6. Median temperature change by H and Adv, 2010s onset + persistence

# %%
# dT_dt_abs_H / dT_dt_abs_advective from section 2 (Kelvin per day); H contribution with blh = 1500 m
plot_continuous_map(dT_dt_abs_H['H_contribution_10_onset'], cm.buda_r, 0, 10,
                    'Kelvin per day', 'appendix/dT_dt_H_onset_2010s')
plot_continuous_map(dT_dt_abs_H['H_contribution_10_persistence'], cm.buda_r, 0, 10,
                    'Kelvin per day', 'appendix/dT_dt_H_persistence_2010s')

# %%
# Sensitivity to the boundary layer height: H contribution with blh = 1000 m and 2000 m,
# same colour scheme / range / units as the 1500 m maps above (divided by 7 like dT_dt_abs_H -> Kelvin per day).
for blh in [1000, 2000]:
    dT_dt_abs_H_blh = xr.open_dataset(f"{PO}/abs_H_contr_10_blh{blh}.nc") / 7
    plot_continuous_map(dT_dt_abs_H_blh['H_contribution_10_onset'], cm.buda_r, 0, 10,
                        'Kelvin per day', f'appendix/dT_dt_H_onset_2010s_blh{blh}')
    plot_continuous_map(dT_dt_abs_H_blh['H_contribution_10_persistence'], cm.buda_r, 0, 10,
                        'Kelvin per day', f'appendix/dT_dt_H_persistence_2010s_blh{blh}')

# %%
plot_continuous_map(dT_dt_abs_advective['adv_contr_2010s_daily_abs_onset'], cm.buda_r, 0, 10,
                    'Kelvin per day', 'appendix/dT_dt_adv_onset_2010s')
plot_continuous_map(dT_dt_abs_advective['adv_contr_2010s_daily_abs_persistence'], cm.buda_r, 0, 10,
                    'Kelvin per day', 'appendix/dT_dt_adv_persistence_2010s')

# %%
# Sensitivity to the boundary layer height: categorical H / Adv / Both map (as in section 2) with the
# H contribution based on blh = 1000 m and 2000 m. Same classification as section 2: 'similar size'
# (= Both) if H and Adv are within 20% of each other, otherwise the larger one (1 = H, 2 = Adv, 3 = Both);
# same colours (H_adv_colors, section 2) and the same advection contribution.
def classify_H_vs_adv(H_data, adv_data, threshold=0.2):
    max_val = np.maximum(np.abs(H_data), np.abs(adv_data))
    diff = np.abs(H_data - adv_data) / (max_val + 1e-10)  # avoid division by zero
    result = xr.where(diff <= threshold, 3,  # similar size
                      xr.where(H_data > adv_data, 1, 2))  # 1 if H larger, 2 if adv larger
    return xr.where(H_data.notnull() & adv_data.notnull(), result, np.nan)  # NaN where either has missing data

def plot_H_vs_adv_barplot(frequencies, max_frequency, fname):
    """Bar chart of the number of grid cells in each class (H / Adv / Both).
    frequencies = counts for classes 1, 2, 3; max_frequency = common y-axis maximum (see below)."""
    fig, ax = plt.subplots(figsize=(6, 5))
    fig.patch.set_alpha(0)

    ax.bar(['H', 'Adv', 'Both'], frequencies, color=H_adv_colors, edgecolor='none')  # H larger, adv larger, similar

    ax.set_xlabel(' ', fontsize=35)
    ax.set_ylabel('Frequency', fontsize=35)
    ax.set_ylim(0, max_frequency * 1.1)
    ax.tick_params(axis='both', labelsize=45)
    ax.ticklabel_format(axis='y', style='scientific', scilimits=(4,4), useMathText=True)
    ax.yaxis.get_offset_text().set_fontsize(35)

    # Remove outer plot lines
    for spine in ax.spines.values():
        spine.set_visible(False)

    ax.grid(False)
    ax.patch.set_alpha(0)

    plt.tight_layout()
    fig.savefig(f'{FIGDIR}/{fname}.png', dpi=100, bbox_inches='tight')
    plt.show()
    plt.close(fig)

# H contribution (Kelvin per day) per boundary layer height; 1500 m = dT_dt_abs_H from section 2
H_contr_by_blh = {1000: xr.open_dataset(f"{PO}/abs_H_contr_10_blh1000.nc") / 7,
                  1500: dT_dt_abs_H,
                  2000: xr.open_dataset(f"{PO}/abs_H_contr_10_blh2000.nc") / 7}

comparison_by_blh = {}
frequencies_by_blh = {}
for blh, H_contr in H_contr_by_blh.items():
    comparison_by_blh[blh] = {}
    frequencies_by_blh[blh] = {}
    for phase in ['onset', 'persistence']:
        comparison_by_blh[blh][phase] = classify_H_vs_adv(H_contr[f'H_contribution_10_{phase}'],
                                                          dT_dt_abs_advective[f'adv_contr_2010s_daily_abs_{phase}'])
        if blh != 1500:  # the 1500 m maps are made in section 2 (main)
            plot_categorical_map(comparison_by_blh[blh][phase], H_adv_colors, [0.5, 1.5, 2.5, 3.5], [1, 2, 3],
                                 ['H', 'Adv', 'Both'], f'appendix/H_vs_adv_{phase}_2010s_blh{blh}')

        # number of grid cells per class (1 = H, 2 = Adv, 3 = Both)
        data = comparison_by_blh[blh][phase].values.flatten()
        data = data[~np.isnan(data)]
        unique, counts = np.unique(data, return_counts=True)
        freq_dict = dict(zip(unique, counts))
        frequencies_by_blh[blh][phase] = [freq_dict.get(cat, 0) for cat in [1, 2, 3]]

# %%
# Bar charts (grid cells per class) for blh 1000 / 1500 / 2000 m, onset + persistence.
# ONE y-axis range for all six, so bar heights are directly comparable across boundary layer heights and week types.
# 1500 m next to its map in main, 1000 m / 2000 m in the appendix.
hadv_max_frequency = max(max(freq) for per_blh in frequencies_by_blh.values() for freq in per_blh.values())

for blh in H_contr_by_blh:
    for phase in ['onset', 'persistence']:
        fname = f'main/barplot_H_vs_adv_{phase}_2010s' if blh == 1500 else f'appendix/barplot_H_vs_adv_{phase}_2010s_blh{blh}'
        plot_H_vs_adv_barplot(frequencies_by_blh[blh][phase], hadv_max_frequency, fname)

# %% [markdown]
# ## 7. Similarity of changes in H with changes in EF and snr (driver of dH), 2010s onset + persistence

# %%
# ---- Sign-agreement comparison: diff_H vs diff_snr vs diff_EF (2010s only) ----
# For each grid cell, classify which driver's sign the sensible-heat change (diff_H)
# agrees with, separately for onset and persistence:
#   1) SNR dominates the change in H: diff_H, diff_snr and diff_EF all share the same sign
#   2) Both variables dominate the change in H: diff_H and diff_snr share the same sign,
#      diff_EF has the opposite sign
#   3) EF dominates the change in H: diff_EF and diff_snr share the same sign,
#      diff_H has the opposite sign
#   0) Other/mixed: none of the above (diff_H and diff_EF share a sign that diff_snr opposes)

# Onset: classify sign agreement between diff_H, diff_snr and diff_EF
H_data = diff_H_onset['diff_H_onset_10']
snr_data = diff_snr_onset['diff_snr_onset_10']
EF_data = diff_EF_onset['diff_EF_onset_10']

same_H_snr = (H_data * snr_data) > 0
same_snr_EF = (snr_data * EF_data) > 0

# 1=SNR dominates, 2=both dominate, 3=EF dominates, 0=other/mixed
result = xr.where(same_H_snr & same_snr_EF, 1,
         xr.where(same_H_snr & ~same_snr_EF, 2,
         xr.where(~same_H_snr & same_snr_EF, 3, 0)))

# Set to NaN where any of the three datasets has missing data
result = xr.where(H_data.notnull() & snr_data.notnull() & EF_data.notnull(), result, np.nan)

comparison_sign = xr.Dataset({'comparison_sign_10': result})

# %%
# Persistence: classify sign agreement between diff_H, diff_snr and diff_EF
H_data = diff_H_persistence['diff_H_persistence_10']
snr_data = diff_snr_persistence['diff_snr_persistence_10']
EF_data = diff_EF_persistence['diff_EF_persistence_10']

same_H_snr = (H_data * snr_data) > 0
same_snr_EF = (snr_data * EF_data) > 0

# 1=SNR dominates, 2=both dominate, 3=EF dominates, 0=other/mixed
result = xr.where(same_H_snr & same_snr_EF, 1,
         xr.where(same_H_snr & ~same_snr_EF, 2,
         xr.where(~same_H_snr & same_snr_EF, 3, 0)))

# Set to NaN where any of the three datasets has missing data
result = xr.where(H_data.notnull() & snr_data.notnull() & EF_data.notnull(), result, np.nan)

comparison_sign_persistence = xr.Dataset({'comparison_sign_10_persistence': result})

# %%
# Categorical colors sampled from cmcrameri's navia palette:
# yellowish for SNR, greenish for Both, blue-ish for EF; gray stays the catch-all "Other".
sign_colors = ["#a8a29e", "#c9e096", "#59a072", "#0a4374"]

plot_categorical_map(comparison_sign['comparison_sign_10'], sign_colors, [-0.5, 0.5, 1.5, 2.5, 3.5], [0, 1, 2, 3],
                     ['Other', 'SNR', 'Both', 'EF'], 'appendix/driver_of_dH_onset_2010s', cbar_label="Driver of $\\Delta$H")

plot_categorical_map(comparison_sign_persistence['comparison_sign_10_persistence'], sign_colors, [-0.5, 0.5, 1.5, 2.5, 3.5], [0, 1, 2, 3],
                     ['Other', 'SNR', 'Both', 'EF'], 'appendix/driver_of_dH_persistence_2010s', cbar_label="Driver of $\\Delta$H")

# %%
# Bar charts (number of grid cells per class) of the driver-of-dH classes, onset and persistence.
# ONE y-axis range for both, so onset and persistence are directly comparable. Colours = sign_colors (maps above).
sign_labels = ['Other', 'SNR', 'Both', 'EF']  # classes 0, 1, 2, 3

def sign_class_frequencies(result):
    data = result.values.flatten()
    data = data[~np.isnan(data)]
    unique, counts = np.unique(data, return_counts=True)
    freq_dict = dict(zip(unique, counts))
    return [freq_dict.get(cat, 0) for cat in [0, 1, 2, 3]]

def plot_driver_barplot(frequencies, max_frequency, fname):
    fig, ax = plt.subplots(figsize=(6, 5))
    fig.patch.set_alpha(0)

    ax.bar(sign_labels, frequencies, color=sign_colors, edgecolor='none')

    ax.set_xlabel(' ', fontsize=15)
    ax.set_ylabel('Frequency', fontsize=35)
    ax.set_ylim(0, max_frequency * 1.1)
    ax.tick_params(axis='both', labelsize=25)
    ax.ticklabel_format(axis='y', style='scientific', scilimits=(4, 4), useMathText=True)
    ax.yaxis.get_offset_text().set_fontsize(35)

    # Remove outer plot lines
    for spine in ax.spines.values():
        spine.set_visible(False)

    ax.grid(False)
    ax.patch.set_alpha(0)

    plt.tight_layout()
    fig.savefig(f'{FIGDIR}/{fname}.png', dpi=100, bbox_inches='tight')
    plt.show()
    plt.close(fig)

sign_frequencies = {'onset': sign_class_frequencies(comparison_sign['comparison_sign_10']),
                    'persistence': sign_class_frequencies(comparison_sign_persistence['comparison_sign_10_persistence'])}
sign_max_frequency = max(max(freq) for freq in sign_frequencies.values())

for phase in ['onset', 'persistence']:
    plot_driver_barplot(sign_frequencies[phase], sign_max_frequency, f'appendix/barplot_driver_of_dH_{phase}_2010s')

# %% [markdown]
# ## 8. Median week-to-week change in SM, t2m, tcc, et, stru, ssrd, 2010s onset + persistence

# %%
# ---- Supplementary variables (2010s): SM, t2m, tcc, ssrd, stru, ET ----
# built by diff_hm_var_suppl-fig.R -> diff_hm_var_{onset,persistence}_2010s.nc
diff_hm_var_onset = xr.open_dataset(f"{PO}/diff_hm_var_onset_2010s.nc")
diff_hm_var_persistence = xr.open_dataset(f"{PO}/diff_hm_var_persistence_2010s.nc")

diff_hm_var_onset['diff_stru'] = diff_hm_var_onset['diff_stru'] * -1  # ERA5 conversion is positive downwards, so we multiply by -1 to make it positive upwards
diff_hm_var_persistence['diff_stru'] = diff_hm_var_persistence['diff_stru'] * -1  # ERA5 conversion is positive downwards, so we multiply by -1 to make it positive upwards

# %%
# Per-variable plotting config: colormap, symmetric color range, units.
suppl_var_config = {
    'SM':   dict(cmap=cm.broc_r,   vmin=-0.05, vmax=0.05, unit='m3/m3'),
    't2m':  dict(cmap=cm.vik,    vmin=-10,   vmax=10,   unit='K'),
    'tcc':  dict(cmap=cm.broc_r,   vmin=-0.6,  vmax=0.6,  unit=None),
    'ssrd': dict(cmap=cm.bam_r,  vmin=-100,  vmax=100,  unit='W/m2'),
    'stru': dict(cmap=cm.bam_r,  vmin=-50,   vmax=50,   unit='W/m2'),
    'et':   dict(cmap=cm.broc_r, vmin=-2,    vmax=2,    unit='mm/day'),
}

for var_key, cfg in suppl_var_config.items():
    label = f'$\\Delta${var_key} in {cfg["unit"]}' if cfg['unit'] else f'$\\Delta$ {var_key}'
    plot_continuous_map(diff_hm_var_onset[f'diff_{var_key}'], cfg['cmap'], cfg['vmin'], cfg['vmax'],
                        label, f'appendix/suppl_{var_key}_onset_2010s')
    plot_continuous_map(diff_hm_var_persistence[f'diff_{var_key}'], cfg['cmap'], cfg['vmin'], cfg['vmax'],
                        label, f'appendix/suppl_{var_key}_persistence_2010s')

# %%
# Histograms of the changes in SM, t2m, tcc, ssrd, stru and ET (2010s): onset (left column) vs persistence (right column).
# The y-axis is shared within each variable's row (onset and persistence directly comparable) but NOT across
# variables (ranges/units differ too much). Bars are coloured with the colormap of the matching map, bin range =
# colour range of the maps (suppl_var_config), median line = area-weighted median.
def plot_suppl_histograms(fname):
    suppl_vars_order = ['SM', 't2m', 'tcc', 'ssrd', 'stru', 'et']
    n_rows = len(suppl_vars_order)

    fig, axes = plt.subplots(n_rows, 2, figsize=(12, 5 * n_rows))
    fig.patch.set_alpha(0)

    for row, var_key in enumerate(suppl_vars_order):
        cfg = suppl_var_config[var_key]
        var_min, var_max = cfg['vmin'], cfg['vmax']
        varname = f'diff_{var_key}'

        onset_raw = diff_hm_var_onset[varname].values.flatten()
        onset_valid = ~np.isnan(onset_raw)
        onset_data = onset_raw[onset_valid]
        onset_weights = area_weights_for(diff_hm_var_onset[varname])[onset_valid]

        persistence_raw = diff_hm_var_persistence[varname].values.flatten()
        persistence_valid = ~np.isnan(persistence_raw)
        persistence_data = persistence_raw[persistence_valid]
        persistence_weights = area_weights_for(diff_hm_var_persistence[varname])[persistence_valid]

        bins = np.linspace(var_min, var_max, 30 + 1)
        bin_centers = (bins[:-1] + bins[1:]) / 2
        normalized = (bin_centers - var_min) / (var_max - var_min) if var_max > var_min else np.full_like(bin_centers, 0.5)
        bar_colors = [cfg['cmap'](nv) for nv in normalized]

        # Shared y-axis across onset & persistence for THIS variable only
        onset_counts, _ = np.histogram(onset_data, bins=bins)
        persistence_counts, _ = np.histogram(persistence_data, bins=bins)
        row_max_frequency = max(onset_counts.max(), persistence_counts.max())

        for col, (week_type, data, weights) in enumerate([('onset', onset_data, onset_weights),
                                                           ('persistence', persistence_data, persistence_weights)]):
            ax = axes[row, col]
            n, bins_out, patches = ax.hist(data, bins=bins, edgecolor='none', alpha=0.75)

            for patch, color in zip(patches, bar_colors):
                patch.set_facecolor(color)

            median = weighted_median(data, weights)  # area-weighted
            ax.plot([median, median], [0, row_max_frequency * 0.85], color='black', linewidth=1.5)
            ax.text(median, row_max_frequency * 0.90, f'{median:.2f}', ha='center', va='bottom', fontsize=35)

            ax.set_title(f'{var_key} \u2013 {week_type}', fontsize=35)
            ax.set_ylabel('Frequency', fontsize=35)
            ax.set_ylim(0, row_max_frequency * 1.15)

            ax.locator_params(axis='x', nbins=4)
            ax.locator_params(axis='y', nbins=4)
            ax.tick_params(axis='both', labelsize=35)
            ax.ticklabel_format(axis='y', style='scientific', scilimits=(4, 4), useMathText=True)
            ax.yaxis.get_offset_text().set_fontsize(35)

            for spine in ax.spines.values():
                spine.set_visible(False)

            ax.grid(False)
            ax.patch.set_alpha(0)

    plt.tight_layout()
    fig.savefig(f'{FIGDIR}/{fname}.png', dpi=100, bbox_inches='tight')
    plt.show()
    plt.close(fig)

plot_suppl_histograms('appendix/suppl_histograms_2010s')

# %% [markdown]
# ## 9. Relative change in H, snr, EF, 2010s onset + persistence

# %%
# Relative change (%) = 100 * change / long-term mean (1980-2019, weeks 1-2088, NON-FROZEN weeks only) of the SAME grid cell.
# ltmean_1980_2019_nonfrozen.nc comes from make_ltmean_1980_2019.py (EF there = LE_mean / (LE_mean + H_mean));
# weeks excluded by weekly_ts/t2m_mean/freeze_mask_filled.nc are left out of the mean, as for t2m_max and soil moisture.
# Cells with a long-term mean below 5 W/m2 (H, snr) or 0.05 (EF) stay blank: a baseline near 0 blows up the percentage.
ltmean = xr.open_dataset(f"{PO}/regional_stats/ar6_test/ltmean_1980_2019_nonfrozen.nc")

H_lt = ltmean['H'].where(ltmean['H'] >= 5)
snr_lt = ltmean['snr'].where(ltmean['snr'] >= 5)
EF_lt = ltmean['EF'].where(ltmean['EF'] >= 0.05)

# %%
plot_continuous_map(100 * diff_H_onset['diff_H_onset_10'] / H_lt, cm.bam_r, -100, 100,
                    '$\\Delta$H relative to long-term mean in %', 'appendix/rel_change_H_onset_2010s')
plot_continuous_map(100 * diff_H_persistence['diff_H_persistence_10'] / H_lt, cm.bam_r, -100, 100,
                    '$\\Delta$H relative to long-term mean in %', 'appendix/rel_change_H_persistence_2010s')

# %%
plot_continuous_map(100 * diff_snr_onset['diff_snr_onset_10'] / snr_lt, cm.bam_r, -50, 50,
                    '$\\Delta$snr relative to long-term mean in %', 'appendix/rel_change_snr_onset_2010s')
plot_continuous_map(100 * diff_snr_persistence['diff_snr_persistence_10'] / snr_lt, cm.bam_r, -50, 50,
                    '$\\Delta$snr relative to long-term mean in %', 'appendix/rel_change_snr_persistence_2010s')

# %%
plot_continuous_map(100 * diff_EF_onset['diff_EF_onset_10'] / EF_lt, cm.bam, -50, 50,
                    '$\\Delta$EF relative to long-term mean in %', 'appendix/rel_change_EF_onset_2010s')
plot_continuous_map(100 * diff_EF_persistence['diff_EF_persistence_10'] / EF_lt, cm.bam, -50, 50,
                    '$\\Delta$EF relative to long-term mean in %', 'appendix/rel_change_EF_persistence_2010s')
