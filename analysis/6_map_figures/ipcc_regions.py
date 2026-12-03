"""IPCC AR6 reference-region helpers for the cDH map and regional-statistics scripts.

Uses the 46 AR6 *land* regions bundled with ``regionmask``.

Provides
--------
* ``add_ipcc_regions(ax)``  -- draw region outlines (+ abbreviations) on a cartopy
  GeoAxes.  One line per map cell; switch everything off with
  ``ipcc_regions.SHOW = False``.
* ``region_index(like)``    -- 2-D (lat, lon) array of AR6 land-region numbers
  (0..45, NaN outside every polygon) on the grid of ``like``.
* ``cell_area_km2_by_lat`` / ``area_weights_2d`` / ``weighted_median`` --
  area-weighted statistics on the 0.25 deg grid;
  ``weighted_iqr`` = area-weighted Q75 - Q25 with the same quantile convention.
"""
import os

import numpy as np
import regionmask
import cartopy.crs as ccrs
import matplotlib.patheffects as pe

import cdh_config as cfg   # paths (analysis/paths.env)

SHOW = True  # toggle: ``ipcc_regions.SHOW = False`` switches all outlines off

EARTH_R_KM = 6371.0
LAND = regionmask.defined_regions.ar6.land  # 46 land regions (GIC ... EAN, WAN)


# --------------------------------------------------------------------------- #
# Grid / statistics helpers
# --------------------------------------------------------------------------- #
def cell_area_km2_by_lat(lat_deg, dlat_deg=0.25, dlon_deg=0.25):
    """km^2 area of a regular lat/lon grid cell, by latitude (same at every longitude)."""
    lat_rad = np.deg2rad(lat_deg)
    dlat_rad = np.deg2rad(dlat_deg)
    dlon_rad = np.deg2rad(dlon_deg)
    return (EARTH_R_KM ** 2) * dlon_rad * (
        np.sin(lat_rad + dlat_rad / 2) - np.sin(lat_rad - dlat_rad / 2)
    )


def area_weights_2d(like):
    """(lat, lon) numpy array of cell areas (km^2) for the grid of ``like`` (DataArray/Dataset)."""
    area_by_lat = cell_area_km2_by_lat(like["lat"].values)
    return np.broadcast_to(area_by_lat[:, None], (like.sizes["lat"], like.sizes["lon"])).copy()


def weighted_median(values, weights):
    """Area-weighted median: the value at which the cumulative weight reaches half of the total weight."""
    order = np.argsort(values)
    values = values[order]
    weights = weights[order]
    cum_weights = np.cumsum(weights)
    cutoff = cum_weights[-1] / 2.0
    return values[np.searchsorted(cum_weights, cutoff)]


def weighted_iqr(values, weights):
    """Area-weighted interquartile range Q75 - Q25.  Same quantile convention as ``weighted_median``
    (smallest value whose cumulative weight reaches q of the total, no interpolation), so Q50 of the
    same arrays is exactly ``weighted_median``."""
    order = np.argsort(values)
    values = values[order]
    cum_weights = np.cumsum(weights[order])
    total = cum_weights[-1]
    return values[np.searchsorted(cum_weights, 0.75 * total)] - values[np.searchsorted(cum_weights, 0.25 * total)]


def region_index(like):
    """AR6 land-region number (0..45) for every cell of ``like``'s (lat, lon) grid; NaN if
    the cell centre lies in no land polygon.  Returns an xarray DataArray (lat, lon)."""
    return LAND.mask(like["lon"], like["lat"])


# --------------------------------------------------------------------------- #
# "Analysed" regions: only regions in which dry events actually occur are
# outlined / labelled / reported (e.g. GIC and RAR are not)
# --------------------------------------------------------------------------- #
HOT_FRAC_NC = os.path.join(cfg.PLOT_DIR, "hot_week_frac.nc")
MIN_FOOTPRINT_CELLS = 100   # a region is "analysed" if >= this many of its cells carry a dry-event
                            # composite (valid hot-week fraction in ANY decade)
_FOOTPRINT = None
_ANALYSED = {}


def _footprint_arrays():
    """(lat, lon, bool footprint): cells with a valid hot_week_frac in ANY decade.  Cached."""
    global _FOOTPRINT
    if _FOOTPRINT is None:
        import xarray as xr
        ds = xr.open_dataset(HOT_FRAC_NC)
        fp = np.zeros(ds[list(ds.data_vars)[0]].shape, bool)
        for v in ds.data_vars:
            fp |= ds[v].notnull().values
        _FOOTPRINT = (ds["lat"].values.copy(), ds["lon"].values.copy(), fp)
        ds.close()
    return _FOOTPRINT


def analysis_footprint(like):
    """bool DataArray on ``like``'s (lat, lon) grid: True where dry events were analysed (any decade)."""
    import xarray as xr
    lat, lon, fp = _footprint_arrays()
    if not (np.allclose(lat, like["lat"].values) and np.allclose(lon, like["lon"].values)):
        raise ValueError("grid of hot_week_frac.nc differs from the grid of `like`")
    return xr.DataArray(fp, coords={"lat": like["lat"], "lon": like["lon"]}, dims=("lat", "lon"))


def analysed_region_numbers(min_cells=None):
    """Sorted AR6 land-region numbers with >= ``min_cells`` (default ``MIN_FOOTPRINT_CELLS``)
    analysis-footprint cells, i.e. the regions in which dry events are actually analysed."""
    min_cells = MIN_FOOTPRINT_CELLS if min_cells is None else min_cells
    if min_cells not in _ANALYSED:
        import xarray as xr
        lat, lon, fp = _footprint_arrays()
        idx = region_index(xr.DataArray(np.zeros(fp.shape), coords={"lat": lat, "lon": lon},
                                        dims=("lat", "lon"))).values
        counts = np.array([np.sum(fp & (idx == k)) for k in range(len(LAND))])
        _ANALYSED[min_cells] = [int(k) for k in np.flatnonzero(counts >= min_cells)]
    return list(_ANALYSED[min_cells])


def analysed_region_codes(min_cells=None):
    """Abbreviations (GIC, NWN, ...) of the analysed regions, in AR6 order."""
    return [LAND.abbrevs[k] for k in analysed_region_numbers(min_cells=min_cells)]


def regions_shown_mask(like):
    """bool numpy array (lat, lon) on ``like``'s grid: False inside the NON-analysed regions (GIC, RAR,
    EAN, WAN), True everywhere else.  Unlike ``display_mask`` there is no footprint restriction, so
    it is safe for fields whose valid cells differ from hot_week_frac.nc (e.g. the decade-based
    percentile version, hot_week_frac_decadal.nc, has ~2000 more valid cells)."""
    idx = region_index(like).values
    hidden = [k for k in range(len(LAND)) if k not in set(analysed_region_numbers())]
    return ~np.isin(idx, hidden)


def display_mask(like):
    """bool DataArray on ``like``'s grid: cells to SHOW on maps of full-grid fields (e.g. long-term
    means) = analysis-footprint cells that do not lie in a NON-analysed region (GIC, RAR, ...)."""
    fp = analysis_footprint(like)
    idx = region_index(like).values
    hidden = [k for k in range(len(LAND)) if k not in set(analysed_region_numbers())]
    return fp.copy(data=fp.values & ~np.isin(idx, hidden))


# --------------------------------------------------------------------------- #
# Map overlay
# --------------------------------------------------------------------------- #
_LABEL_POINTS = None


def _label_points():
    """(region number, abbrev, shapely Point) per region: representative point (always inside the
    polygon) of the region's largest polygon.  Cached."""
    global _LABEL_POINTS
    if _LABEL_POINTS is None:
        pts = []
        for num, abbrev, poly in zip(LAND.numbers, LAND.abbrevs, LAND.polygons):
            if poly.geom_type == "MultiPolygon":
                poly = max(poly.geoms, key=lambda p: p.area)
            pts.append((int(num), abbrev, poly.representative_point()))
        _LABEL_POINTS = pts
    return _LABEL_POINTS


def add_ipcc_regions(ax, labels=True, regions="analysed", lw=0.6, edgecolor="0.15", alpha=0.85,
                     fontsize=8, zorder=102, lat_range=(-60, 80)):
    """Overlay AR6 land-region outlines (and abbreviations) on a cartopy GeoAxes.

    Call right after ``ax.set_extent(...)``.  zorder 102 puts the lines above the
    semi-transparent ocean/lake overlay (zorder 100) used in the manuscript maps.
    ``regions="analysed"`` (default) draws/labels only regions in which dry events actually occur
    (>= ``MIN_FOOTPRINT_CELLS`` analysed cells, see ``analysed_region_numbers``); ``"all"`` draws
    all 46.  Labels outside ``lat_range`` (Antarctica) are skipped.  No-op if ``SHOW`` is False.
    """
    if not SHOW:
        return
    shown = set(analysed_region_numbers() if regions == "analysed" else range(len(LAND)))
    ax.add_geometries([LAND.polygons[k] for k in sorted(shown)], crs=ccrs.PlateCarree(),
                      facecolor="none", edgecolor=edgecolor, linewidth=lw, alpha=alpha, zorder=zorder)
    if labels:
        halo = [pe.withStroke(linewidth=2.5, foreground="white", alpha=0.8)]
        for num, abbrev, pt in _label_points():
            if num in shown and lat_range[0] <= pt.y <= lat_range[1]:
                ax.text(pt.x, pt.y, abbrev, transform=ccrs.PlateCarree(), ha="center",
                        va="center", fontsize=fontsize, color="k", zorder=zorder + 1,
                        path_effects=halo)
