#!/bin/bash
# mesh runs, $2 at a time; finished ones are skipped. $1 = stage
cd "$(dirname "$0")" || exit 9; mkdir -p runs
j(){ [ -f "runs/B$1_N$2_$4_$5$6.json" ] || echo "$1 $2 $3 $4 $5 $7 ${6:+tag=$6}"; }
z=0.3125; F="canonical alt"
{ case $1 in
0) j 20 64 $z canonical none; j 100 64 1 canonical none; for l in T1T2 T2 T1; do for f in $F; do j 20 64 $z $f $l; j 100 64 1 $f $l; done; done;;
1) j 20 128 $z canonical none; j 100 128 1 canonical none "" halos=1; for l in T1T2 T2 T1; do for f in $F; do j 20 128 $z $f $l; j 100 128 1 $f $l "" halos=1; done; done;;
2) for s in 2 3; do j 20 128 $z canonical none _s$s seed=$s; j 100 128 1 canonical none _s$s "seed=$s halos=1"; for f in $F; do j 20 128 $z $f T1T2 _s$s seed=$s; j 100 128 1 $f T1T2 _s$s "seed=$s halos=1"; done; done;;
3) for f in $F; do for s in .02 .03 .08; do j 20 64 $z $f T1T2 _sig$s sig=$s; j 100 64 1 $f T1T2 _sig$s sig=$s; done; j 20 64 $z $f T1T2 _ex x2=0; j 100 64 1 $f T1T2 _ex x2=0; done;;
4) j 20 128 $z canonical none _ns ns=48; j 100 128 1 canonical none _ns ns=48; j 20 128 $z canonical T1T2 _ns ns=48; j 100 128 1 canonical T1T2 _ns ns=48; j 20 128 $z canonical T1T2 _dl dlr=0.1; j 100 128 1 canonical T1T2 _dl dlr=0.1;;
5) j 50 128 1 canonical none "" halos=1; for f in $F; do j 50 128 1 $f T1T2 "" halos=1; done;;
6) j 20 256 $z canonical none; j 100 256 1 canonical none; for f in $F; do j 20 256 $z $f T1T2; j 100 256 1 $f T1T2; done;;
esac; } | tr -s ' ' | sed 's/ *$//' | nice -n 10 xargs -P $2 -L 1 python3 -W ignore -B mesh.py run >> run_all.log 2>&1
echo "stage $1 exit $?" >> run_all.log
