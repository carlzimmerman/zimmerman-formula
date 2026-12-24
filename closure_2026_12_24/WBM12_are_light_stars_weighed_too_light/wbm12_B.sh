#!/bin/bash
# WBM12 part B: five lists side by side, then the sum.   bash wbm12_B.sh
export OMP_NUM_THREADS=2
for l in U R close N cN; do
  nice -n 10 python3 -B -W ignore wbm12_B.py $l > wbm12_B_$l.out 2>&1 &
done
wait
cat wbm12_B_U.out wbm12_B_R.out wbm12_B_close.out wbm12_B_N.out wbm12_B_cN.out > wbm12_B.out
python3 -B -W ignore wbm12_B.py sum >> wbm12_B.out 2>&1
rm wbm12_B_U.out wbm12_B_R.out wbm12_B_close.out wbm12_B_N.out wbm12_B_cN.out
cat wbm12_B.out
