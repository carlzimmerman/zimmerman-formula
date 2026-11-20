#!/bin/bash
# CSA1 A3: footing-tied form B refits after the late chain (pid $1) exits
cd "$(dirname "$0")"
export OMP_NUM_THREADS=4
while kill -0 "$1" 2>/dev/null; do sleep 5; done
run() { echo "=== $* start $(date +%H:%M:%S)"; nice -n 10 python3 -W ignore "$@" 2>&1 | grep -v "r = self"; }
run csa1_cmb.py fit B5c
run csa1_cmb.py fit B5a
echo "=== all done $(date +%H:%M:%S)"
