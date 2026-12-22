#!/bin/bash
# all mesh runs, at most 2 at a time; finished ones are skipped. Order: standard runs, then the law
cd "$(dirname "$0")" || exit 9
j(){ [ -f "runs/B$1_N$2_$4_D$5$6.json" ] || echo "$1 $2 $3 $4 $5 tag=$6 $7"; }
{
for b in "20 128 0.3125" "100 128 1"; do
  j $b canonical none; for f in canonical alt; do for D in 2 3 5.55 10 12.5 20 50 200 crit; do j $b $f $D; done; done; done
for s in 2 3; do j 20 128 0.3125 canonical none _s$s seed=$s; j 100 128 1 canonical none _s$s seed=$s; for f in canonical alt; do for D in 5.55 10 12.5 20 crit; do j 20 128 0.3125 $f $D _s$s seed=$s; done; for D in 3 5.55; do j 100 128 1 $f $D _s$s seed=$s; done; done; done
j 20 64 0.3125 canonical none; for D in 5.55 12.5 50; do j 20 64 0.3125 canonical $D; done
j 20 128 0.3125 canonical none _ns ns=48; for D in 5.55 12.5; do j 20 128 0.3125 canonical $D _ns ns=48; j 20 128 0.3125 canonical $D _dl dlr=0.1; done
j 20 256 0.3125 canonical none; for D in 5.55 12.5 50; do j 20 256 0.3125 canonical $D; done; for D in 5.55 12.5 50; do j 20 256 0.3125 alt $D; done; for f in canonical alt; do j 20 256 0.3125 $f crit; done
j 100 256 1 canonical none; for D in 3 5.55; do j 100 256 1 canonical $D; done; j 100 256 1 alt 5.55
} | tr -s ' ' | sed 's/ $//; s/ tag=$//; s/ tag= / /' | nice -n 10 xargs -P 2 -L 1 python3 -B mesh.py run > run_all.log 2>&1
echo "all runs exit $?" >> run_all.log
