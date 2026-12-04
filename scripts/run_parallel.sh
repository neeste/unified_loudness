#!/bin/bash
# Full reproduction plus the AM-after-DN test (Sec. IV C 3: frozen ID parameters, spontaneous rate) with NJ parallel jobs.
# Uses octave-cli if found, otherwise MATLAB. Restartable: a finished job leaves $UL_WORK/done/<job> (delete it to rerun
# the job), and cache rows are checkpointed. The A jobs run in parallel, then the B and C jobs in order.
# Usage, from anywhere (UL_WORK defaults to work/ in the repository root, as in run_all.sh):
#   UL_WORK=/path/to/work NJ=8 bash scripts/run_parallel.sh            # all jobs (about 1 h on 8 cores)
#   bash scripts/run_parallel.sh 'A1_am_*' A3_id                       # only the jobs matching these patterns
# Progress is in $UL_WORK/logs/progress, one log per job in $UL_WORK/logs/<job>.log.
cd "$(dirname "$0")/.." || exit 1; R=$PWD; export UL_WORK="${UL_WORK:-$PWD/work}"; NJ="${NJ:-4}"
mkdir -p "$UL_WORK/done" "$UL_WORK/logs" "$UL_WORK/jobs"; W=$UL_WORK
if command -v octave-cli >/dev/null; then OC='octave-cli -q --eval'; elif command -v matlab >/dev/null; then OC='matlab -singleCompThread -batch'; else echo "need octave-cli or matlab"; exit 1; fi
# Some systems have an unusable xargs first on the PATH; prefer the system one.
XARGS=$(command -v /usr/bin/xargs || command -v xargs)
[ -f model/data/noise_phases_numpy.mat ] || python3 model/tools/export_noise_phases.py model/data/noise_phases_numpy.mat
# Quote the repository and work paths for the generated job files: single quotes for the shell (' -> '\''), and for
# the MATLAB/Octave string inside the double-quoted --eval argument (' -> '', then \ " $ ` escaped for the shell).
RQ=${R//\'/\'\\\'\'}; WQ=${W//\'/\'\\\'\'}
RM=${R//\'/\'\'}; RM=$(printf '%s' "$RM" | sed 's/[\\"$`]/\\&/g')   # plain assignments: bash 3.2 keeps \ in "${x//...}"
mk() { n=$1; shift; { echo "cd '$RQ'; export UL_WORK='$WQ'; export OMP_NUM_THREADS=1; set -e"; for c in "$@"; do echo "$c"; done; } > "$W/jobs/$n.sh"; }
o() { printf "%s \"addpath('%s/scripts'); ul_setup_paths(); %s\"" "$OC" "$RM" "$1"; }
# bash 3.2 (macOS /bin/bash) brace-expands {a,b} inside "$(f "...'x'...")"; pass MATLAB cell literals via variables.
VL_DNGF="{'sum','hsr','lsr'}"; CF_NEA="{0, 'meanN'}"
for p in step3 step4_1 step4_2 step4_3 step5 sr d400 d50; do
  mk A1_am_$p "$(o "vset = @vset_none; vlab = {'none'}; cdir = fullfile(ul_work(), 'cache'); part = '$p'; run('scripts/am/cache_part.m')")"
  mk A2_dngf_$p "$(o "vset = @vset_dngf; vlab = $VL_DNGF; cdir = fullfile(ul_work(), 'cache_dngf'); part = '$p'; run('scripts/am/cache_part.m')")"
done
mk A3_dn_inst "$(o "mode = 'inst'; run('scripts/loudness/dn_run.m')")"
mk A3_dn_avg "$(o "mode = 'avg'; run('scripts/loudness/dn_run.m')")"
mk A3_nea "$(o "cf = $CF_NEA; run('scripts/loudness/nea_run.m')")"
mk A3_duration "$(o "run('scripts/loudness/loudness_duration.m')")"
mk A3_id "$(o "id_prof_ps2(1.0083, 0.0050, 'frozen')")" "python3 scripts/id/fit_ps3.py \"\$UL_WORK/id/ps_frozen.mat\" wm,ps" "$(o "thr_ps()")" "python3 scripts/id/thr_ps.py"
mk A3_id_bootprof "$(o "id_prof_ps2(1.0083, 0.0050, 'a1.0083_w0.005')")"
mk B1_table_cls "python3 scripts/table_cls.py"
mk B2_am_fit "$(o "v = 1; tagf = 'FROZEN'; run('scripts/am/am_fit_frozen.m')")" "$(o "run('scripts/export_am_data.m')")"
for vv in 1 2 3 "1 2"; do t=${vv// /}; mk B3_dngf_fit_$t "$(o "vv = [$vv]; tagf = 'DNGF_$t'; cdirf = fullfile(ul_work(), 'cache_dngf'); pp = [1947.7 0.074 1.0083 0.0050]; run('scripts/am/fit_eval_dng2.m')")"; done
mk C1_figures "bash scripts/collect_figure_data.sh" "cd scripts/figures && python3 make_plt_fig1.py && python3 make_plt_figs.py && mkdir -p \"\$UL_WORK/figures\" && cp *.plt \"\$UL_WORK/figures/\""
mk C2_boot "mkdir -p \"\$UL_WORK/bootstrap\"" "python3 scripts/bootstrap/boot_id.py \"\$UL_WORK/id\" 1000 \"\$UL_WORK/bootstrap/id_boot.json\" ps_a1.0083_w0.005.mat 0.0742639531" "python3 scripts/bootstrap/boot_am.py \"\$UL_WORK/fitFROZEN_grid_v1.mat\" \"\$UL_WORK/am_data.json\" 2000 \"\$UL_WORK/bootstrap/am_boot.json\""
# Optional arguments select jobs by name pattern; the default is all jobs.
sel() { [ ${#PAT[@]} -eq 0 ] && return 0; n=$(basename "$1" .sh); for q in "${PAT[@]}"; do case $n in $q) return 0;; esac; done; return 1; }
PAT=("$@")
run1() { n=$(basename "$1" .sh); [ -f "$W/done/$n" ] && return 0; echo "$(date) start $n" >> "$W/logs/progress"; if bash "$1" > "$W/logs/$n.log" 2>&1; then touch "$W/done/$n"; echo "$(date) done $n" >> "$W/logs/progress"; else echo "$(date) FAIL $n" >> "$W/logs/progress"; fi; }
export -f run1; export W
for f in "$W"/jobs/A*.sh; do sel "$f" && printf '%s\0' "$f"; done | "$XARGS" -0 -P"$NJ" -n1 bash -c 'run1 "$0"'
for f in "$W"/jobs/B*.sh "$W"/jobs/C*.sh; do sel "$f" && run1 "$f"; done
echo "finished $(date)" > "$W/logs/STATUS"; grep -c FAIL "$W/logs/progress" || true
