#!/bin/bash
# WBM12 part C.   bash wbm12_C.sh known   (made-up skies first)   then   bash wbm12_C.sh read
export OMP_NUM_THREADS=2
T=${TMPDIR:-/tmp}/wbm12_C_$$
mkdir -p "$T"
if [ "$1" = known ]; then KS="known"; O=wbm12_C_known.out; else KS="none main colour on speeds shape"; O=wbm12_C.out; fi
for k in $KS; do for f in canonical alt; do echo "$f $k"; done; done | nice -n 10 xargs -P 5 -L 1 sh -c 'python3 -B -W ignore wbm12_C.py read "$1" "$2" > "$0/$2_$1.txt" 2>&1' "$T"
cat "$T"/*.txt > $O
if [ "$1" != known ]; then python3 -B wbm12_C.py words >> $O 2>&1; fi
cat $O
