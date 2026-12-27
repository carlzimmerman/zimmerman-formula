#!/bin/bash
# WBM30, C1: made-up changes with known answers, pair by pair (8 skies each) and star by star (8 each). Every line lands in its own small file, then in known.out.
cd "$(dirname "$0")" || exit 1; O=../../_external_data/wbm30/known; mkdir -p $O; export OMP_NUM_THREADS=1
( for i in 0 1 2 3; do for c in "0 0" "0.5 0.5" "1 1"; do set -- $c; a=$((2*i)); echo "wbm30.py plant old $1 $2 $a $((a+2)) $O/pair_$1_$i.txt"; echo "wbm30.py plant old $1 $2 $a $((a+2)) student stars $O/star_$1_$i.txt"; done; done ) | xargs -P ${NP:-5} -L 1 bash -c 'o="${@: -1}"; nice python3 -B "${@:1:$#-1}" > "$o" 2>&1' _
cat $O/pair_*.txt $O/star_*.txt > known.out; echo done
