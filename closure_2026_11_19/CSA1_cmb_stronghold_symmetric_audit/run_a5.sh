#!/bin/bash
cd "$(dirname "$0")"; export OMP_NUM_THREADS=4
while kill -0 "$1" 2>/dev/null; do sleep 5; done
run() { echo "=== $* start $(date +%H:%M:%S)"; nice -n 10 python3 -W ignore "$@" 2>&1 | grep -v "r = self"; }
run csa1_cmb.py fit L6T
export CSA1_REF=L6T
run csa1_cmb.py hess
run csa1_late.py predict
run csa1_late.py late
echo "=== all done $(date +%H:%M:%S)"
