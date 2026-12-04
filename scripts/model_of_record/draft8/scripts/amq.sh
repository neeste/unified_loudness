#!/bin/bash
cd /tmp/d8
J=("WM_r10 509.0 0.1246 0.1" "PS_r05 551.3 0.0985 0.05" "WM_r05 420.9 0.1259 0.05")
for j in "${J[@]}"; do set -- $j; for c in 4 2 8; do
  [ -f /tmp/work/fit${1}_c${c}_v1.json ] && continue
  while [ $(pgrep -c octave-cli) -ge 2 ]; do sleep 5; done
  OMP_NUM_THREADS=1 UL_WORK=/tmp/work nohup octave-cli -q --eval "addpath('/tmp/repro/scripts'); ul_setup_paths(); v = 1; cg = $c; tagf = '${1}_c$c'; s2f = @s2_nodn; rr = $4; pp = [$2 $3 1.0083 0.0050]; run('/tmp/repro/scripts/am/am_fit_s2.m')" > am_${1}_c$c.log 2>&1 &
  sleep 3; done; done; wait
