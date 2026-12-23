#!/bin/bash
# two processes at a time, one per footing; a finished table is kept
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1; mkdir -p ofc2_model
nice -n 10 python3 -W ignore -B ofc2_model.py map
for f in canonical alt; do (for n in 1 0.5 0.75 1.25 1.5 2 3; do [ -f ofc2_model/null_${f}_$n.npz ] || nice -n 10 python3 -W ignore -B ofc2_model.py null $f $n >> ofc2_model.out; done) & done; wait
