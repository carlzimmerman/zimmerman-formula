#!/bin/bash
# OLR1 second program: puts one set of random sums (old | rule | rule2 | plain) into the copied tree and runs the two blind programs there unchanged. bash s_score.sh KIND ; output in _external_data/olr1/second_work/out
# KWH2B's program looks for a table of source distances one folder above the tree; -P and PYTHONPATH make it enter the tree through the link second_work/t/tree, beside which that folder is linked too.
H=$(cd "$(dirname "$0")" && pwd); R=$(cd "$H/../../.." && pwd); W=$R/_external_data/olr1/second_work; K=$1; export OPENBLAS_NUM_THREADS=1
mkdir -p $W/t $W/out; ln -sfn ../../second $W/t/tree; ln -sfn "$(cd "$R/.." && pwd)/_external_data" $W/t/_external_data
B=$W/../second/closure_2026_12_22/CLF5_lone_galaxies_weigh_the_clock/blind; T=$W/t/tree/closure_2026_12_22/KWH2B_blind_light_on_a_second_sky
nice -n 5 python3 -W ignore -B $H/s_put.py $K || exit 1
cd /tmp
(for m in control real; do nice -n 5 python3 -W ignore -B $B/b_fit.py $m > $W/out/${K}_clf5b_$m.out 2> $W/out/${K}_clf5b_$m.err; done; cp $B/b_fit_real.json $W/out/${K}_b_fit_real.json) &
(for m in checks real; do PYTHONPATH=$T nice -n 5 python3 -W ignore -B -P $T/kwh2b_fit.py $m > $W/out/${K}_kwh2b_$m.out 2> $W/out/${K}_kwh2b_$m.err; done) &
wait; cat $W/out/${K}_*.err; echo "$K done"
