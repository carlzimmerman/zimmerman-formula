#!/bin/bash
# RDS1 addendum A2: one line per case: foot halo h slope err cut. Made-up skies first, then the real sky. Usage: rds1_sharp_run.sh <foot> <halo> [h slope err [cut]]
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
for m in live1 live2; do python3 -W ignore -B rds1_sharp.py mock $1 $2 $m 0 1 ${@:3} && python3 -W ignore -B rds1_sharp.py real $1 $2 $m 1 ${@:3}; done
