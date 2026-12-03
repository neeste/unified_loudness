#!/bin/bash
cd /tmp/ulm
for fL in 2 3 4 5 6 8 12; do
  while [ $(pgrep -c octave-cli) -ge 4 ]; do sleep 10; done
  OMP_NUM_THREADS=1 nohup octave-cli -q --eval "tag='v13_1'; fL=$fL; cg=[4]; Aig=[3e-3 1e-2 3e-2]; smg=exp(linspace(log(0.01), log(3), 18)); run('/tmp/ulm/run_v11_fit.m')" > /tmp/v16fit_$fL.log 2>&1 &
  sleep 3
done
wait
