#!/bin/bash
# SHO38, after the fact: where the misfit sits (s38_after.py) and a mean that lets galaxies scatter (s38_after_re.py). About one minute on seven processes.
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1
for p in e0 e1 e2 src rad gal two; do python3 -B s38_after.py $p > parts/log_after_$p.txt 2>&1 & done; wait
for p in ml prof prof0 prof1 prof2 prof3; do python3 -B s38_after.py $p > parts/log_after_$p.txt 2>&1 & done; wait
python3 -B s38_after_re.py real & for m in 0 1 2 3; do python3 -B s38_after_re.py mocks $m & done; wait
python3 -B s38_after_print.py > s38_after.out; python3 -B s38_after_re.py print > s38_after_re.out
