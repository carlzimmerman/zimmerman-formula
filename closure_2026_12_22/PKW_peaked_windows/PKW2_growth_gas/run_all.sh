#!/bin/bash
# mesh runs, at most 3 at a time; finished ones are skipped. $1 = stage
cd "$(dirname "$0")" || exit 9; mkdir -p runs
j(){ [ -f "runs/B$1_N$2_$4_$5$6.json" ] || echo "$1 $2 $3 $4 $5 $7 ${6:+tag=$6}"; }
z=0.3125; F="canonical alt"
{ case $1 in
1) j 20 64 $z canonical none; j 100 64 1 canonical none
   for l in m3 m3J2 m3J1 m4 m4J2 m4J1; do for f in $F; do j 20 64 $z $f $l; j 100 64 1 $f $l; done; done;;
2) for s in "" 2 3; do t=${s:+_s$s}; g=${s:+seed=$s}; j 20 128 $z canonical none "$t" "$g"; j 100 128 1 canonical none "$t" "$g"
   L="m3 m3J2"; [ -z "$s" ] && L="m3 m3J2 m4 m3J1"; for l in $L; do for f in $F; do j 20 128 $z $f $l "$t" "$g"; j 100 128 1 $f $l "$t" "$g"; done; done; done
   j 20 128 $z canonical none _ns ns=48; j 20 128 $z canonical m3 _ns ns=48; j 20 128 $z canonical m3 _dl dlr=0.1
   j 100 128 1 canonical none _ns ns=48; j 100 128 1 canonical m3 _ns ns=48; j 100 128 1 canonical m3 _dl dlr=0.1;;
3) j 20 256 $z canonical none; j 100 256 1 canonical none; j 20 256 $z canonical m3; j 100 256 1 canonical m3; j 20 256 $z alt m3; j 100 256 1 alt m3; j 20 256 $z canonical m3J2; j 100 256 1 canonical m3J2; j 20 256 $z canonical m4;;
esac; } | tr -s ' ' | sed 's/ *$//' | nice -n 10 xargs -P 3 -L 1 python3 -W ignore -B mesh.py run >> run_all.log 2>&1
echo "stage $1 exit $?" >> run_all.log
