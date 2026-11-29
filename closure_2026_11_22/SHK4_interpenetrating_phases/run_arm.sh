#!/bin/sh
# SHK4: one arm, one footing, one supply, one N_z: $1 arm, $2 footing, $3 supply, $4 NZ, $5.. masses. k_th from shk4_kth_<supply>.json (N_z 400 BASE).
arm=$1; fo=$2; sup=$3; NZ=$4; shift 4
export SHK4_OUTD=runs_$sup
if [ "$sup" = "S2" ]; then export SHK4_LAMBDA_9p4=0.4496251698570734 SHK4_LAMBDA_10p45=0.6996441979480941; fi
for m in "$@"; do
  kth=$(python3 -I -c "import json;print(json.load(open('shk4_kth_$sup.json'))['$fo|$m']['k_th'])")
  /usr/bin/time -p nice -n 19 python3 -I -B shk4_fluid.py $arm $fo $m 1.5 $kth $NZ
done
