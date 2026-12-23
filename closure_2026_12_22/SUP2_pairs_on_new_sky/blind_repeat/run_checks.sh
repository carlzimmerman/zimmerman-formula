#!/bin/sh
# Every check, on the blocks at hand. The sign of g2 was found before (g2sign.json) and is not written again. No tangential signal of real pairs is made here.
cd "$(dirname "$0")" || exit 1
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
clang -O3 -ffast-math -march=native -shared -fPIC -o ../../../_external_data/sup2_blind/ring.so ring.c -lm || exit 1
nice -n 10 python3 s2_sources.py > check_sources.out 2>&1 || exit 1
nice -n 10 python3 -W ignore check_kernel.py > check_kernel.out 2>&1
nice -n 10 python3 check_singles.py > check_singles.out 2>&1
nice -n 10 python3 check_plant.py A > check_plant_A.out 2>&1
nice -n 10 python3 check_plant.py B > check_plant_B.out 2>&1
nice -n 10 python3 expected.py > expected.out 2>&1
nice -n 10 python3 final.py --turned > final_turned.out 2>&1
nice -n 10 python3 check_plant.py C 30 > check_plant_C.out 2>&1
