#!/bin/sh
# PMX1 section 4: SHK1's MAIN arm on supply S1 (as SHK1's run_S1_arms.sh), modified copy with the PMX1 recorder
export SHK1_ZGRID=equal SHK1_OUTD=shk1_runs SHK1_DTFAC=0.25
for fo in canonical alt; do for m in 9.4 10.45; do
  kth=$(python3 -I -c "import json;print(json.load(open('../SHK1_shock_heat_pays_switch/shk1_kth_S1.json'))['$fo|$m']['k_th'])")
  /usr/bin/time -p nice -n 19 python3 -I -B pmx1_shk1_fluid.py main $fo $m 1.5 $kth 400
done; done
