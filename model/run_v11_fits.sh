#!/bin/bash
cd /tmp/ulm
until [ -f results/v11_5_cache_step3_1.mat ] && [ -f results/v11_5_cache_step3_2.mat ] && [ -f results/v11_5_cache_step3_3.mat ] && [ -f results/v11_5_cache_step5.mat ] && [ -f results/v11_5_cache_step4_1.mat ] && [ -f results/v11_5_cache_step4_2.mat ] && [ -f results/v11_5_cache_step4_3.mat ]; do sleep 30; done
sleep 30
OMP_NUM_THREADS=1 octave --no-gui -q --eval "addpath('/tmp/ulm/src'); merge_v11_step4('/tmp/ulm', 5); merge_v11_step3('/tmp/ulm', 5)" > /tmp/v11_merge.log 2>&1
L="cg=[1 2 4]; Aig=[0 1e-3 3e-3 1e-2 3e-2 0.1]; smg=exp(linspace(log(0.01), log(3), 18));"
S="cg=[1 2 4]; Aig=[0 1e-4 1e-3 1e-2]; smg=exp(linspace(log(0.002), log(1), 18));"
PO="cg=[1 2 4]; Aig=[0 1e-3 1e-2 3e-2 0.1 0.3]; smg=exp(linspace(log(0.002), log(3), 18)); pooled=true;"
jobs=("tag='v11_1'; $L" "tag='v11_1'; $PO" "tag='v11_2'; $S" "tag='v11_3'; $S" "tag='v11_4'; $S" "tag='v11_5'; $S")
names=(1 1p 2 3 4 5)
for k in 0 1 2 3 4 5; do
  while [ $(pgrep -c octave-cli) -ge 4 ]; do sleep 20; done
  OMP_NUM_THREADS=1 nohup octave --no-gui -q --eval "${jobs[$k]} run('/tmp/ulm/run_v11_fit.m')" > /tmp/v11fit_${names[$k]}.log 2>&1 &
  sleep 5
done
