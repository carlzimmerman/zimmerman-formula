#!/bin/bash
# lone lumps, $1 at a time; finished ones are skipped. The standard run does not depend on the mass or the footing
cd "$(dirname "$0")" || exit 9; mkdir -p runs
c(){ [ -f "runs/C_$1_$2_z$3_$4_$5.json" ] || echo "ONE $1 $2 $3 $4 $5"; }
{ for s in ball lump; do for z in 2 5 10; do c $s 1e+12 $z canonical none; for f in canonical alt; do for M in 1e+09 1e+12 1e+14; do for l in m3 m4; do c $s $M $z $f $l; done; done; done; done; done
  for s in ball lump; do for z in 2 5; do for f in canonical alt; do for l in m3J1 m3J2; do c $s 1e+12 $z $f $l; done; done; done; done
} | nice -n 10 xargs -P $1 -L 1 python3 -W ignore -B collapse.py
python3 -B collapse.py table
