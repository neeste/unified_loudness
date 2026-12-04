#!/bin/bash
# Reproduce all numbers and figures of the paper from the frozen model. Run from the repository root.
# Requires GNU Octave or MATLAB (octave-cli is used if found, otherwise matlab), Python 3 with NumPy and SciPy,
# and PLT 5.16 for rendering. Approximate single-core times are given per step; the parts of step 4 are independent.
# scripts/run_parallel.sh runs the same jobs (plus the AM-after-DN test) in parallel.
set -e; cd "$(dirname "$0")"; export UL_WORK="${UL_WORK:-$PWD/work}"; mkdir -p "$UL_WORK"
if command -v octave-cli >/dev/null; then ENG=octave; elif command -v matlab >/dev/null; then ENG=matlab; else echo "need octave-cli or matlab"; exit 1; fi
RM=${PWD//\'/\'\'}   # single quotes doubled for the MATLAB/Octave string (plain assignment: bash 3.2 keeps \ in "${x//...}")
O() { if [ $ENG = octave ]; then octave-cli -q --eval "addpath('$RM/scripts'); ul_setup_paths(); $1"
      else matlab -singleCompThread -batch "addpath('$RM/scripts'); ul_setup_paths(); $1"; fi; }
# 1. Loudness (Figs. 2 and 3, Table II): DN per sample, DN on time-averaged rate, NEA. About 1.5 h.
O "mode = 'inst'; run('scripts/loudness/dn_run.m')"
O "mode = 'avg'; run('scripts/loudness/dn_run.m')"
O "cf = {0, 'meanN'}; run('scripts/loudness/nea_run.m')"
python3 scripts/table_cls.py
# 2. Loudness and duration (Fig. 4). About 10 min.
O "run('scripts/loudness/loudness_duration.m')"
# 3. Intensity discrimination, frozen read-out (Fig. 5, Table S4 first row) and thresholds in quiet. About 10 min.
O "id_prof_ps2(1.0083, 0.0050, 'frozen')"
python3 scripts/id/fit_ps3.py "$UL_WORK/id/ps_frozen.mat" wm,ps
O "thr_ps()"
python3 scripts/id/thr_ps.py
# 4. AM caches for the frozen front end (one variant). About 1.5 h per part on one core; parts are independent.
for p in step3 step4_1 step4_2 step4_3 step5 sr d400 d50; do
  O "vset = @vset_none; vlab = {'none'}; cdir = fullfile(ul_work(), 'cache'); part = '$p'; run('scripts/am/cache_part.m')"
done
# 5. AM fit with the frozen spike-count noise, training and held-out sets (Figs. 6 and 7, Table S5). About 15 min.
O "v = 1; tagf = 'FROZEN'; run('scripts/am/am_fit_frozen.m')"
O "run('scripts/export_am_data.m')"
# 6. Figures (pltfiles; render with PLT as in scripts/figures/README.md).
bash scripts/collect_figure_data.sh
(cd scripts/figures && python3 make_plt_fig1.py && python3 make_plt_figs.py)
# 7. Bootstrap CIs for Table S2. A_sat and w are fixed at the frozen values (an earlier bootstrap over the 3 x 3
#    A_sat x w grid selected every grid point, so the ID data do not identify them). T_m is also fixed (log c and
#    log T_m correlated at -0.97), so the product c*T_m and the two level scales are refitted.
#    The AM bootstrap uses the per-point thresholds that step 5 stores. Under a minute of Python in total.
#    For the grid version, make all 9 profiles (a in 0.5 1.0083 2, w in 0.0025 0.005 0.01) and omit the glob.
O "id_prof_ps2(1.0083, 0.0050, 'a1.0083_w0.005')"
mkdir -p "$UL_WORK/bootstrap"
python3 scripts/bootstrap/boot_id.py "$UL_WORK/id" 1000 "$UL_WORK/bootstrap/id_boot.json" ps_a1.0083_w0.005.mat 0.0742639531
python3 scripts/bootstrap/boot_am.py "$UL_WORK/fitFROZEN_grid_v1.mat" "$UL_WORK/am_data.json" 2000 "$UL_WORK/bootstrap/am_boot.json"
