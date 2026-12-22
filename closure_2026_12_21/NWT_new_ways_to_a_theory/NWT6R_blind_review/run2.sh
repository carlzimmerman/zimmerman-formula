#!/bin/bash
# one process at a time
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
nice -n 10 python3 twobody.py > twobody.out 2>&1
: > grade2.out
for f in canonical alt; do for x in 1.778 2.32; do nice -n 10 python3 grade2.py $f $x >> grade2.out 2>&1; done; done
