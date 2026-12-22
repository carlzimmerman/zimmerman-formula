#!/bin/bash
# halo boxes: 25 Mpc (cell 0.2) and 50 Mpc (cell 0.4) to today, cold particles' groups kept. $1 at a time
cd "$(dirname "$0")" || exit 9; mkdir -p runs
j(){ [ -f "runs/B$1_N$2_$4_$5$6.json" ] || echo "$1 $2 $3 $4 $5 halos=1 $7 ${6:+tag=$6}"; }
{ for b in 25 50; do for s in "" 2; do t=${s:+_s$s}; g=${s:+seed=$s}; j $b 128 1 canonical none "$t" "$g"; for f in canonical alt; do j $b 128 1 $f T1T2 "$t" "$g"; done; done; done
  j 25 128 1 canonical T2; j 25 128 1 canonical T1; } | tr -s ' ' | sed 's/ *$//' | nice -n 10 xargs -P $1 -L 1 python3 -W ignore -B mesh.py run >> run_halo_boxes.log 2>&1
echo "halo boxes exit $?" >> run_halo_boxes.log
