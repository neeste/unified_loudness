#!/bin/bash
# wait for v6 caches, then start v7 step3/step4 caches
while pgrep -f run_v6_cache >/dev/null; do sleep 30; done
cd /tmp/ulm
for p in step3 step4; do OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 nohup octave --no-gui -q --eval "part='$p'; run('/tmp/ulm/run_v7_cache.m')" > /tmp/v7_$p.log 2>&1 & done
