#!/bin/bash
cd /tmp/ulm
while pgrep -f run_v13_fits.sh > /dev/null; do sleep 20; done
for v in 2 3 4 5 6 7 8; do
  while [ $(pgrep -c octave-cli) -ge 4 ]; do sleep 20; done
  OMP_NUM_THREADS=1 nohup octave-cli -q --eval "tag='v13_$v'; Jmax=6; cg=[2 4 8]; Aig=[1e-3 3e-3 1e-2 3e-2 0.1]; smg=exp(linspace(log(0.01), log(3), 18)); run('/tmp/ulm/run_v11_fit.m')" > /tmp/v13fitcap_$v.log 2>&1 &
  sleep 5
done
