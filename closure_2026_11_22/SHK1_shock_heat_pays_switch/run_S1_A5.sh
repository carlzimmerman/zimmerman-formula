#!/bin/sh
# A5 (POST HOC diagnostics) on supply S1: MAIN at N_z 200 and 800 (canonical), and the pooled-payment arm pp (all cells)
export SHK1_ZGRID=equal SHK1_OUTD=fluid_runs_S1 SHK1_DTFAC=0.25
for m in 9.4 10.45; do
  kth=$(python3 -I -c "import json;print(json.load(open('shk1_kth_S1.json'))['canonical|$m']['k_th'])")
  for N in 200 800; do /usr/bin/time -p nice -n 19 python3 -I -B shk1_fluid.py main canonical $m 1.5 $kth $N; done
done
for fo in canonical alt; do for m in 9.4 10.45; do
  kth=$(python3 -I -c "import json;print(json.load(open('shk1_kth_S1.json'))['$fo|$m']['k_th'])")
  /usr/bin/time -p nice -n 19 python3 -I -B shk1_fluid.py pp $fo $m 1.5 $kth 400
done; done
