#!/bin/bash
# all refits of both repaired programs, then the 16 skies of the first; restartable, seven at a time
cd "$(dirname "$0")"; L=../../_external_data/hbm5
{ for s in AC A; do for f in canonical alt; do for p in run run2; do echo $p $f:$s:base; done; done; done
for x in canonical:AC:nobright alt:AC:nobright canonical:AC:seed2 canonicalx10:AC:base; do echo run $x; echo run2 $x; done; echo run canonical:AC:half
for r in f1 q02 nodet q05 sig10 noadc err0 err6; do for f in canonical alt; do for s in AC C A; do echo run $f:$s:$r; echo run2 $f:$s:$r; done; done; done
for k in $(seq 0 15); do echo sky $k; done; } | nice -n 10 xargs -P 7 -L 1 python3 refit.py > $L/all.log 2>&1
touch $L/all_done
