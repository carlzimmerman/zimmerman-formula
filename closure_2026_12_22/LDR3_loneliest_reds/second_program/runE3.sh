#!/bin/sh
# star masses raised with redshift: hosts, companions and lines again. usage: runE3.sh D BC D | runE3.sh E E   (first: sample to build again; rest: samples to fit)
b=$1; shift
LDR3_DRIFT=1 python3 s19_buildE.py $b > cache/log_d1$b 2>&1
for n in $*; do
LDR3_DRIFT=1 python3 s9_real.py main 40 $n > cache/log_d3$n 2>&1 &
[ $n = BC ] && LDR3_DRIFT=2 python3 s9_real.py main 40 $n > cache/log_d4$n 2>&1 &
LDR3_WAGAIN=1 LDR3_DRIFT=1 python3 s9_real.py main 40 $n > cache/log_d5$n 2>&1 &
[ $n = BC ] && LDR3_WAGAIN=1 LDR3_DRIFT=2 python3 s9_real.py main 40 $n > cache/log_d6$n 2>&1 &
wait
done
