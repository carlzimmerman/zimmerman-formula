#!/bin/bash
# the forecast: rows given as arguments, both footings, 6 at a time. DWP1_SEEDS: list of seeds
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1; S="${DWP1_SEEDS:-1}"; T=""; [ -n "$DWP1_MUTATE" ] && T="_MUTATE"
for r in "$@"; do for f in canonical alt; do for s in $S; do echo "$f $r $s"; done; done; done | xargs -P 6 -L 1 sh -c 'python3 -u -B dwp1_forecast.py $0 $1 $2 > runs/$0_$1_$2'"$T"'.out 2>&1'
