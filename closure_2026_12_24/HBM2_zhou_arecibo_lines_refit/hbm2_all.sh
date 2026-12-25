#!/bin/bash
# every run of the page, seven at a time, low priority
export VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
{ for x in canonical:AC canonical:C canonical:A alt:AC alt:C canonical:Cw canonical:F canonical:Fcal canonical:ACF canonical:ACFcal alt:ACFcal R1NFW:AC R2DC14:AC; do echo $x:base; done
for r in q02 f1 q05 nodet sig10 noadc; do for f in canonical alt; do for s in AC C A; do echo $f:$s:$r; done; done; done; } | nice -n 10 xargs -P 7 -n 1 python3 -B hbm2.py run
