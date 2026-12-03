#!/bin/bash
cd /tmp/ulm
run() { OMP_NUM_THREADS=1 nohup octave --no-gui -q --eval "part='$1'; run('/tmp/ulm/run_v13_cache.m')" > /tmp/v13_$1.log 2>&1 & sleep 3; }
for p in step4_1 step4_2 step4_3 step5; do run $p; done
for p in step3_1 step3_2 step3_3; do while [ $(pgrep -c octave-cli) -ge 4 ]; do sleep 30; done; run $p; done
until [ -f results/v13_8_cache_step3_1.mat ] && [ -f results/v13_8_cache_step3_2.mat ] && [ -f results/v13_8_cache_step3_3.mat ] && [ -f results/v13_8_cache_step5.mat ] && [ -f results/v13_8_cache_step4_1.mat ] && [ -f results/v13_8_cache_step4_2.mat ] && [ -f results/v13_8_cache_step4_3.mat ]; do sleep 30; done
sleep 20
OMP_NUM_THREADS=1 octave --no-gui -q --eval "addpath('/tmp/ulm/src'); merge_v13_step4('/tmp/ulm', 8); merge_v13_step3('/tmp/ulm', 8)" > /tmp/v13_merge.log 2>&1
for v in 1 2 3 4 5 6 7 8; do
  while [ $(pgrep -c octave-cli) -ge 4 ]; do sleep 20; done
  OMP_NUM_THREADS=1 nohup octave --no-gui -q --eval "tag='v13_$v'; cg=[2 4 8]; Aig=[1e-3 3e-3 1e-2 3e-2 0.1]; smg=exp(linspace(log(0.01), log(3), 18)); run('/tmp/ulm/run_v11_fit.m')" > /tmp/v13fit_$v.log 2>&1 &
  sleep 5
done
