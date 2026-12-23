#!/bin/bash
# Rebuilds every box of GDP and EDG. usage: run.sh <new empty output folder>. Hours on one core; the lane ran 5 to 8 at a time.
set -e; H=$(cd "$(dirname "$0")" && pwd); O=$1; mkdir -p "$O"; clang -O3 -ffast-math -march=native -o "$O/gdp" "$H/gdp.c" -lm; "$O/gdp" test
Y="0.03 0.1 0.3 1 3 10"
for s in $(seq 1 21); do "$O/gdp" run 500 $s 40 -1 012 $Y; done > "$O/boxes.dat"
for s in $(seq 101 106); do "$O/gdp" run 1000 $s 40 -1 01 $Y; done >> "$O/boxes.dat"
for s in $(seq 1 12); do "$O/gdp" run 500 $s 160 -1 0 $Y; done >> "$O/boxes.dat"
for s in $(seq 1 8); do "$O/gdp" run 500 $s 40 1 0 $Y; done > "$O/electric.dat"
for s in $(seq 201 208); do for f in 0 0.05 0.1 0.2 0.3; do FILL=$f "$O/gdp" run 500 $s 40 -1 0 0.1 0.3 1 | sed "s/^/$f /"; done; done > "$O/fillings.dat"
