#!/bin/bash
# MBF3 control runs (sequential): C4b no-ambient held state, stiffness on, and the two MUTATE runs
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 mbf3_run.py --M 1e11 --start heldnoamb --w 1000 --tend 10
python3 mbf3_run.py --M 1e11 --start held1 --w 230 --tend 10 --stiff
MBF3_MUTATE=1 python3 mbf3_run.py --M 1e11 --start held2 --w 230 --tend 3
MBF3_MUTATE=1 python3 mbf3_run.py --M 1e11 --start unheld --w 230 --tend 3
