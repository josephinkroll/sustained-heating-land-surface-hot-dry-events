"""Path configuration for the Python scripts.

Reads ``analysis/paths.env`` (the one file to edit, shared with the R and shell scripts); an environment
variable of the same name as a key in that file overrides it. Usage::

    import cdh_config as cfg
    cfg.PLOT_DIR, cfg.FIG_DIR, ...

    DATA_DIR      processed data root           WEEKLY_DIR   <DATA_DIR>/weekly_ts
    DAILY_DIR     <DATA_DIR>/daily_ts           PLOT_DIR     <DATA_DIR>/plotting_output
    DRYNESS_FILE  <DATA_DIR>/dryness_index/DI_19802019.nc
    RDATA_DIR     intermediate .RData / .rds    FIG_DIR      figures and tables
    RAW_DIR       raw products (cdo.sh only)    PFT_FILE     ESA CCI 14-PFT file
    GRID_FILE     0.25 degree grid template     CDO_BIN      cdo executable
"""
import os
from pathlib import Path

# Location of paths.env: analysis/paths.env, one folder above this file (analysis/6_map_figures/).
# Found relative to this file, so the scripts can be started from any working directory.
ENV_FILE = Path(__file__).resolve().parent.parent / "paths.env"


# Read paths.env into a dict {KEY: value}: one KEY=value per line, '#' lines and blank lines are skipped,
# quotes around a value are removed.
def _read_env(path):
    """KEY=value lines; blank lines and lines starting with '#' are ignored."""
    cfg = {}
    for line in path.read_text().splitlines():
        line = line.strip()
        if line and not line.startswith("#") and "=" in line:
            key, val = line.split("=", 1)
            cfg[key.strip()] = val.strip().strip("\"'")
    return cfg


_CFG = _read_env(ENV_FILE)


# Value of one key: an environment variable of the same name wins over paths.env; a key that is set in
# neither stops the script with an error.
def _get(key):
    val = os.environ.get(key) or _CFG.get(key)
    if not val:
        raise KeyError(f"{key} is not set in {ENV_FILE}")
    return val


# Processed data: the root from paths.env and the fixed sub-folders below it that the scripts read and write.
DATA_DIR = _get("CDH_DATA_DIR")
WEEKLY_DIR = os.path.join(DATA_DIR, "weekly_ts")
DAILY_DIR = os.path.join(DATA_DIR, "daily_ts")
PLOT_DIR = os.path.join(DATA_DIR, "plotting_output")
DRYNESS_FILE = os.path.join(DATA_DIR, "dryness_index", "DI_19802019.nc")

# The other locations, each taken directly from paths.env.
RDATA_DIR = _get("CDH_RDATA_DIR")   # intermediate R objects (.RData, .rds)
FIG_DIR = _get("CDH_FIG_DIR")       # figures and tables
RAW_DIR = _get("CDH_RAW_DIR")       # raw daily products
PFT_FILE = _get("CDH_PFT_FILE")     # ESA CCI plant functional types
GRID_FILE = _get("CDH_GRID_FILE")   # 0.25 degree grid template
CDO_BIN = _get("CDH_CDO_BIN")       # cdo executable
