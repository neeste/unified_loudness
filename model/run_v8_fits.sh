#!/bin/bash
# wait for all v8 caches, then fit the 8 SFIE variants, 3 at a time
cd /tmp/ulm
until [ -f results/v8_8_cache_step3.mat ] && [ -f results/v8_8_cache_step4.mat ] && [ -f results/v8_8_cache_step5.mat ]; do sleep 30; done
sleep 30
for v in 1 2 3 4 5 6 7 8; do
  while [ $(pgrep -c octave-cli) -ge 4 ]; do sleep 20; done
  OMP_NUM_THREADS=1 nohup octave --no-gui -q --eval "tag='v8_$v'; cg=[1 2]; Aig=[0 1e-3 1e-2 3e-2]; smg=exp(linspace(log(0.002), log(1), 14)); run('/tmp/ulm/run_v6_fit.m')" > /tmp/v8fit_$v.log 2>&1 &
  sleep 5
done
