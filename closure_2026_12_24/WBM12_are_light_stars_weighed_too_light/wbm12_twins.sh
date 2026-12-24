#!/bin/bash
# WBM12, afterwards: all lists.   bash wbm12_twins.sh
export OMP_NUM_THREADS=1
T=${TMPDIR:-/tmp}/wbm12_twins_$$
mkdir -p "$T"
for w in shape trend; do for l in U R close N cN; do echo "$w $l"; done; done | nice -n 10 xargs -P 5 -L 1 sh -c 'python3 -B -W ignore wbm12_twins.py "$1" "$2" > "$0/$1_$2.txt" 2>&1' "$T"
cat "$T"/shape_U.txt "$T"/shape_R.txt "$T"/shape_close.txt "$T"/shape_N.txt "$T"/shape_cN.txt "$T"/trend_U.txt "$T"/trend_R.txt "$T"/trend_close.txt "$T"/trend_N.txt "$T"/trend_cN.txt > wbm12_twins.out
cat wbm12_twins.out
