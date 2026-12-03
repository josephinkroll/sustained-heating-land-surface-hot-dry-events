#!/usr/bin/env bash
# blh sensitivity of the H contribution (2010s hot weeks) + categorical
# "H vs advection" figures, one set per boundary layer height.
#
#   tmux new -s blh_sens
#   bash analysis/4_energy_budget/run_blh_sensitivity.sh      (from the repository root, or give the full path)
#
# Paths and interpreters (CDH_RSCRIPT, CDH_PYTHON) come from analysis/paths.env.
#
# Step 1 (R):  H contribution for BLH_RUN, H only (advection does not depend
#              on blh and already exists) -> plotting_output/abs_H_contr_10_blh<blh>.nc
# Step 2 (py): categorical maps + bar charts for BLH_PLOT (BLH_RUN plus the
#              1500 m baseline that already exists)
#              -> blh_sensitivity/ below CDH_FIG_DIR
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export CDH_ROOT="$(cd "$HERE/../.." && pwd)"   # repository root
source "$HERE/../load_paths.sh"
BLH_RUN=${BLH_RUN:-1000,2000}
BLH_PLOT=${BLH_PLOT:-1000,1500,2000}

cd "$CDH_ROOT"
echo "[$(date '+%F %T')] start; BLH_RUN=$BLH_RUN BLH_PLOT=$BLH_PLOT"
free -g | head -2

echo "[$(date '+%F %T')] step 1: H contribution"
"$CDH_RSCRIPT" analysis/4_energy_budget/H_advection_contr_2010s.R blh="$BLH_RUN" run_adv=FALSE

echo "[$(date '+%F %T')] step 2: categorical figures"
MPLBACKEND=Agg "$CDH_PYTHON" analysis/6_map_figures/H_vs_adv_categories_blh.py "$BLH_PLOT"

echo "[$(date '+%F %T')] ALL DONE"
