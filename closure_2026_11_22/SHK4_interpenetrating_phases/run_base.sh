#!/bin/sh
# SHK4: BASE runs. $1 = supply tag (S1 or S2). S1: lambda 1 (9.4, 10.45, 11.5); S2: SHK1's lambda* (9.4, 10.45).
sup=$1
export SHK4_OUTD=runs_$sup
if [ "$sup" = "S2" ]; then export SHK4_LAMBDA_9p4=0.4496251698570734 SHK4_LAMBDA_10p45=0.6996441979480941; MS="9.4 10.45"; else MS="9.4 10.45 11.5"; fi
for fo in canonical alt; do for m in $MS; do
  /usr/bin/time -p nice -n 19 python3 -I -B shk4_fluid.py base $fo $m 1.5 nan 400
done; done
