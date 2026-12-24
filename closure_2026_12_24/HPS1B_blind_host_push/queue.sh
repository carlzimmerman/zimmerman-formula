#!/bin/sh
# waits for the vote, then runs jobs.txt, three at a time
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
cd "$(dirname "$0")"
while pgrep -f 'runset.py vote' >/dev/null; do sleep 2; done
tr '\n' '\0' < jobs.txt | xargs -0 -n1 -P3 -I{} nice -n 10 sh -c 'python3 {} 2>>../../_external_data/hps1b/err.txt'
