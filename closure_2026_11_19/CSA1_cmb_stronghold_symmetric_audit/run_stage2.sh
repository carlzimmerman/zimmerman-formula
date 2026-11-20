#!/bin/bash
# CSA1 stage 2 (amendment A2): sequential, one python process at a time (OMP 4)
cd "$(dirname "$0")"
export OMP_NUM_THREADS=4
run() { echo "=== $* start $(date +%H:%M:%S)"; nice -n 10 python3 -W ignore "$@" 2>&1 | grep -v "r = self"; }
run csa1_cmb.py fit L6P
run csa1_cmb.py fit B6P
run csa1_cmb.py equiv
run csa1_cmb.py mut1
run csa1_cmb.py hess
run csa1_late.py predict
run csa1_late.py late
run csa1_late.py mut3
run csa1_cmb.py fit N1
run csa1_cmb.py fit L7A
run csa1_cmb.py hmcode
run csa1_cmb.py fit L7K
echo "=== all done $(date +%H:%M:%S)"
