#!/bin/bash
# lone halos, $1 at a time; finished ones are skipped. $2 = stage
cd "$(dirname "$0")" || exit 9; mkdir -p runs
MS="1e12 1e13 1e14 1e11 1e15 1e10"
{ case $2 in
1) for M in $MS; do for p in hist mean; do echo $M $p canonical none .05 1; for f in canonical alt; do for l in T1T2 T2 T1; do echo $M $p $f $l .05 1; done; done; done; done;;
2) for M in $MS; do for f in canonical alt; do for s in .02 .03 .08; do echo $M hist $f T1T2 $s 1; done; echo $M hist $f T1T2 .05 0; echo $M hist $f big .05 1; done; done;;
esac; } | nice -n 10 xargs -P $1 -L 1 python3 -W ignore -B halo.py one
echo "halo stage $2 exit $?"
