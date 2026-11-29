#!/bin/sh
# A3 supply S1: MAIN, M1, M3, DG for one footing (argument), k_th from shk1_kth_S1.json
export SHK1_ZGRID=equal SHK1_OUTD=fluid_runs_S1 SHK1_DTFAC=0.25
fo=$1
for arm in main m1 m3 dg; do for m in 9.4 10.45; do
  kth=$(python3 -I -c "import json;print(json.load(open('shk1_kth_S1.json'))['$fo|$m']['k_th'])")
  /usr/bin/time -p nice -n 19 python3 -I -B shk1_fluid.py $arm $fo $m 1.5 $kth 400
done; done
