#!/bin/sh
# AMENDMENTS A1 (POST HOC): MAIN with every dt limit 5x smaller (DTFAC 0.05) on the four S1 cells; separate outputs.
for fo in canonical alt; do for m in 9.4 10.45; do
  kth=$(python3 -I -c "import json;print(json.load(open('shk3_kth_S1.json'))['$fo|$m']['k_th'])")
  ( SHK3_OUTD=runs_A1_dtfac005 SHK3_DTFAC=0.05 /usr/bin/time -p nice -n 19 python3 -I -B shk3_fluid.py main $fo $m 1.5 $kth 400 ) &
done; done; wait
