#!/bin/bash
# CSA1 after L6: sequential, one python process at a time (OMP 4). Waits for the L6 fit (pid given) to exit first.
cd "$(dirname "$0")"
export OMP_NUM_THREADS=4
while kill -0 "$1" 2>/dev/null; do sleep 5; done
echo "=== L6 finished $(date +%H:%M:%S)"
run() { echo "=== $* start $(date +%H:%M:%S)"; nice -n 10 python3 -W ignore "$@" 2>&1 | grep -v "r = self"; }
run csa1_cmb.py equiv
run csa1_cmb.py fit B6
run csa1_cmb.py mut1
run csa1_cmb.py hess
run csa1_late.py predict
run csa1_late.py late
run csa1_late.py mut3
run csa1_cmb.py fit L7A
run csa1_cmb.py fit N1
run csa1_cmb.py hmcode
run csa1_cmb.py fit L7K
echo "=== all done $(date +%H:%M:%S)"
