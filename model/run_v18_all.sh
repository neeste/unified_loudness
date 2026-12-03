#!/bin/bash
cd /tmp/ulm
for c in vlong_4_cont v_4_cont v_4_1cyc v_2.5_cont d_2.5_800 d_2.5_400 d_4_500 d_4_400 d_4_250; do
  while [ $(pgrep -c octave-cli) -ge 4 ]; do sleep 10; done
  OMP_NUM_THREADS=1 nohup octave-cli -q --eval "cond='$c'; run('/tmp/ulm/run_v18_cycles.m')" > /tmp/v18_$c.log 2>&1 &
  sleep 3
done
wait
