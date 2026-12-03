#!/bin/bash
cd /tmp/ulm
while [ ! -f results/v6_cache_step4.mat ]; do sleep 30; done; sleep 30
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 nohup octave --no-gui -q --eval "tag='v6'; cg=[1 2]; Aig=[0 1e-3 1e-2 3e-2 0.1 0.3]; run('/tmp/ulm/run_v6_fit.m')" > /tmp/v6fit.log 2>&1 &
while [ ! -f results/v7_cache_step4.mat ] || [ ! -f results/v7_cache_step3.mat ] || [ ! -f results/v7_cache_step5.mat ]; do sleep 30; done; sleep 30
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 nohup octave --no-gui -q --eval "tag='v7'; cg=[1 2]; Aig=[0 1e-3 1e-2]; smg=exp(linspace(log(0.002), log(1), 16)); run('/tmp/ulm/run_v6_fit.m')" > /tmp/v7fit.log 2>&1 &
