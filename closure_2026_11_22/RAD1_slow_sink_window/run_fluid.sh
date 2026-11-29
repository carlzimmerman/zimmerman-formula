#!/bin/sh
# RAD1 S-FL: SHK1's S1 BASE and MAIN runs re-run from the recorder copy rad1_fluid.py (same env and arguments as
# SHK1's run_S1_base.sh / run_S1_arms.sh; k_th read from SHK1's shk1_kth_S1.json, read-only). 4 processes at once.
# Usage (from this folder): sh run_fluid.sh SCRATCH_DIR
export SHK1_ZGRID=equal SHK1_OUTD=fluid_runs SHK1_DTFAC=0.25 RAD1_REC_DIR="$1"
KTH=../SHK1_shock_heat_pays_switch/shk1_kth_S1.json
{
for fo in canonical alt; do for m in 9.4 10.45; do
  echo "base $fo $m 1.5 nan 400"
  kth=$(python3 -I -c "import json;print(json.load(open('$KTH'))['$fo|$m']['k_th'])")
  echo "main $fo $m 1.5 $kth 400"
done; done
} | xargs -P 4 -L 1 sh -c '/usr/bin/time -p nice -n 19 python3 -I -B rad1_fluid.py "$0" "$1" "$2" "$3" "$4" "$5"'
