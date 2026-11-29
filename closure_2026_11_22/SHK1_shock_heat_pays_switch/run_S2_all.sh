#!/bin/sh
# A3 supply S2 (lambda* from shk1_lambda.json; KA-SUP(S2) FAILS -> words NOT EVALUABLE, numbers reported): all arms
export SHK1_ZGRID=equal SHK1_OUTD=fluid_runs_S2 SHK1_DTFAC=0.25
export SHK1_LAMBDA_9p4=$(python3 -I -c "import json;print(json.load(open('shk1_lambda.json'))['9.4']['lambda_star'])")
export SHK1_LAMBDA_10p45=$(python3 -I -c "import json;print(json.load(open('shk1_lambda.json'))['10.45']['lambda_star'])")
for fo in canonical alt; do for m in 9.4 10.45; do
  /usr/bin/time -p nice -n 19 python3 -I -B shk1_fluid.py base $fo $m 1.5 nan 400
done; done
/usr/bin/time -p nice -n 19 python3 -I -B shk1_fluid.py base canonical 10.45 1.5 nan 200
nice -n 19 python3 -I -B shk1_kth.py fluid_runs_S2 S2
for arm in main m1 m3 dg pp; do for fo in canonical alt; do for m in 9.4 10.45; do
  kth=$(python3 -I -c "import json;print(json.load(open('shk1_kth_S2.json'))['$fo|$m']['k_th'])")
  /usr/bin/time -p nice -n 19 python3 -I -B shk1_fluid.py $arm $fo $m 1.5 $kth 400
done; done; done
