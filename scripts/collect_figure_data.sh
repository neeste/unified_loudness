#!/bin/bash
# Copy the frozen-model results into scripts/figures/data for make_plt_figs.py.
set -e; H="$(cd "$(dirname "$0")" && pwd)"; W="${UL_WORK:-$H/../work}"; D="$H/figures/data"; mkdir -p "$D"
cp "$W/dn_inst.json" "$W/nea.json" "$W/fig/fig4_duration.json" "$W/am_data.json" "$D/"
cp "$W/id/ps_frozen.json" "$D/id_frozen.json"
cp "$W/fitFROZEN_v1.json" "$D/am_frozen.json"
echo "figure data in $D"
