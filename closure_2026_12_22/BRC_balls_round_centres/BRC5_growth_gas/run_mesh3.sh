#!/bin/bash
# finest mesh, 256^3: the gas box first, then sigma and reading B on 64^3, then other seeds, then step checks, then the 100 Mpc box. $1 at a time
cd "$(dirname "$0")" || exit 9; mkdir -p runs; z=0.3125
j(){ [ -f "runs/B$1_N$2_$4_$5$6.json" ] || echo "$1 $2 $3 $4 $5 $7 ${6:+tag=$6}"; }
{ j 20 256 $z canonical none; for f in canonical alt; do j 20 256 $z $f T1T2; done
  for f in canonical alt; do j 20 64 $z $f T1T2 _ex x2=0; j 100 64 1 $f T1T2 _ex x2=0; for s in .02 .03 .08; do j 20 64 $z $f T1T2 _sig$s sig=$s; j 100 64 1 $f T1T2 _sig$s sig=$s; done; done
  for s in 2 3; do j 20 128 $z canonical none _s$s seed=$s; j 100 128 1 canonical none _s$s seed=$s; for f in canonical alt; do j 20 128 $z $f T1T2 _s$s seed=$s; j 100 128 1 $f T1T2 _s$s seed=$s; done; done
  j 20 128 $z canonical none _ns ns=48; j 100 128 1 canonical none _ns ns=48; j 20 128 $z canonical T1T2 _ns ns=48; j 100 128 1 canonical T1T2 _ns ns=48; j 20 128 $z canonical T1T2 _dl dlr=0.1; j 100 128 1 canonical T1T2 _dl dlr=0.1
  j 100 256 1 canonical none; for f in canonical alt; do j 100 256 1 $f T1T2; done; } | tr -s ' ' | sed 's/ *$//' | nice -n 10 xargs -P $1 -L 1 python3 -W ignore -B mesh.py run >> run_mesh3.log 2>&1
echo "run_mesh3 exit $?" >> run_mesh3.log
