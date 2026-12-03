#!/bin/bash
cd /tmp/ulm
# step3 as soon as a core frees up
while [ $(pgrep -c octave-cli) -ge 4 ]; do sleep 30; done
OMP_NUM_THREADS=1 nohup octave --no-gui -q --eval "part='step3'; run('/tmp/ulm/run_v11_cache.m')" > /tmp/v11_step3.log 2>&1 &
