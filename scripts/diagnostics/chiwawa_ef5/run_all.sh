#!/usr/bin/env bash
# =====================================================================
# run_all.sh  -  the whole experiment, in order (about 15 minutes)
#
# Usage:  bash setup.sh [--official] && bash run_all.sh
# =====================================================================
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
PY="${CHI_WORK:-$HOME/chiwawa_ef5}/venv/bin/python"
export PYTHONDONTWRITEBYTECODE=1

"$PY" build_networks.py          # networks.csv, terrain.csv
"$PY" basin_edge.py              # edge_margin.csv, edge_shift.csv
"$PY" run_dhsvm.py               # five runs of one year
"$PY" score_runs.py --check      # flow_bias.csv, flow_bias_monthly.csv
"$PY" check_class_codes.py       # class_codes.csv
"$PY" ef5_uniform_rain.py        # ef5_uniform_rain.csv
