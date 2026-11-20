#!/bin/bash
# CSA1 CMB stage, sequential, single process at a time, OMP 4 threads
cd "$(dirname "$0")"
export OMP_NUM_THREADS=4
for s in "ka" "fit L6" "equiv" "fit B6" "mut1" "hess" "fit L7A" "fit N1" "hmcode" "fit L7K"; do
  echo "=== $s start $(date +%H:%M:%S)"
  nice -n 10 python3 csa1_cmb.py $s 2>&1 | grep -v -i warning | grep -v "r = self"
done
echo "=== all done $(date +%H:%M:%S)"
