#!/bin/sh
# final look, E's speeds read: main row first, then all rows. at most 3 at a time
python3 s9_real.py main 100 E > cache/log_m 2>&1
one() { for r in $1; do python3 s9_real.py $r 40 $2; done > cache/log_rows_$3 2>&1; }
one "no103 paironce r30_200 r75_300" E 1 &
one "gas0 gas45 zlow" E 2 &
one "zhigh err10 err35 hostsA hostsB" E 3 &
wait
