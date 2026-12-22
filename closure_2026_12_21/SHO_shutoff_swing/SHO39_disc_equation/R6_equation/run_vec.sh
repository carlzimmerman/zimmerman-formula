#!/bin/bash
cd "$(dirname "$0")" || exit 9
export OMP_NUM_THREADS=1
rm -f store/*.npz; bash run_make.sh
for i in 0 1 2; do nice -n 10 python3 -B r6_vector.py make $i 3 > out/vecmake_$i.out 2>&1 & done
wait
nice -n 10 python3 -B r6_score.py vecF_2 vecF_1 vecF_4 heat_s_2@g0 heat_s_2@can heat_s_2@alt vecF_2@g0 heat_s_1.4 heat_s_2.8 > out/score2.out 2>&1
