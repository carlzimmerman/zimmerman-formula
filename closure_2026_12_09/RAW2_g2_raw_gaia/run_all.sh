#!/bin/bash
# RAW2: four workers (two per footing), nice 10; each run checkpointed in runs/.
R=../../dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/stage_A_nss0.npz
A="primary K1 K2 K4 K5 MUTATE F6 F1 F2 F3 F4 F5 F7 F8 F9 F10"
B="S1m S1p S2a S2b S3 S4m S4p S5m S5p S6a S6b S7 S8a S8b S9a S9b S11a S11b F11 F12 F13 F14 K3"
for fo in canonical alt; do
  OMP_NUM_THREADS=1 nice -n 10 python3 -I -B raw2_fit.py $R $fo $A > work/fit_${fo}_A.log 2>&1 &
  OMP_NUM_THREADS=1 nice -n 10 python3 -I -B raw2_fit.py $R $fo $B > work/fit_${fo}_B.log 2>&1 &
done
wait
