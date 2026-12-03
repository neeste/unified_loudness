#!/bin/bash
cd /tmp/ulm
oc() { OMP_NUM_THREADS=1 nohup octave-cli -q --eval "$1" > $2 2>&1 & sleep 3; }
slot() { while [ $(pgrep -c octave-cli) -ge 4 ]; do sleep 15; done; }
for p in step5 step4_1 step4_2 step4_3 step3_1 step3_2 step3_3; do slot; oc "part='$p'; run('/tmp/ulm/run_v17_cache.m')" /tmp/v17_$p.log; done
for p in sr d400 d50; do slot; oc "part='$p'; run('/tmp/ulm/run_v17_heldout_cache.m')" /tmp/v17_$p.log; done
wait
octave-cli -q --eval "addpath('/tmp/ulm/src'); merge_v13_step4('/tmp/ulm', 3, 'v17'); merge_v13_step3('/tmp/ulm', 3, 'v17')" > /tmp/v17_merge.log 2>&1
for v in 1 2 3; do slot; oc "tag='v17_$v'; cg=[2 4 8]; Aig=[1e-3 3e-3 1e-2 3e-2 0.1]; smg=exp(linspace(log(0.01), log(3), 18)); run('/tmp/ulm/run_v11_fit.m')" /tmp/v17fit_$v.log; done
wait
echo ALLDONE
