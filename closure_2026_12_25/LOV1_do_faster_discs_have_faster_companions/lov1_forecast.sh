#!/bin/bash
# LOV1: leftover speeds for each footing and width, then every made-up sky, five at a time
cd "$(dirname "$0")"
for a in "canonical W20" "alt W20" "canonical W50" "alt W50"; do echo $a; done | xargs -P 4 -L 1 python3 -B -W ignore -c 'import sys; from lov1_lib import discs; discs(sys.argv[1], sys.argv[2])'
for p in main rows0 rows1; do for f in canonical alt; do for b in EAGLE TNG100 Simba TNG300; do echo $b $f $p; done; done; done | xargs -P 5 -L 1 nice -n 5 python3 -B -W ignore lov1_sky.py
