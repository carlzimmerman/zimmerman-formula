#!/bin/bash
# CSA1 late-time stages after the CMB chain (pid $1) exits; one process at a time
cd "$(dirname "$0")"
export OMP_NUM_THREADS=4
while kill -0 "$1" 2>/dev/null; do sleep 5; done
run() { echo "=== $* start $(date +%H:%M:%S)"; nice -n 10 python3 -W ignore "$@" 2>&1; }
run csa1_late.py predict
run csa1_late.py late
run csa1_late.py mut3
echo "=== all done $(date +%H:%M:%S)"
