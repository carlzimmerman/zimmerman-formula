#!/bin/bash
# RDS1 addendum A3: <foot> <halo> [h slope err [cut]]: both live halos, both readings
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
for m in live1 live2; do for r in S P; do python3 -W ignore -B rds1_sharp2.py run $1 $2 $m $r ${@:3} || exit 1; done; done
