#!/bin/sh
# A3 supply S1 (p 1.5, lambda 1), equal-mass zones, BASE runs and KA-RES
export SHK1_ZGRID=equal SHK1_OUTD=fluid_runs_S1 SHK1_DTFAC=0.25
for fo in canonical alt; do for m in 9.4 10.45; do
  /usr/bin/time -p nice -n 19 python3 -I -B shk1_fluid.py base $fo $m 1.5 nan 400
done; done
/usr/bin/time -p nice -n 19 python3 -I -B shk1_fluid.py base canonical 10.45 1.5 nan 200
