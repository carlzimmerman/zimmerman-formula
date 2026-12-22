#!/bin/bash
# RBS1's known-answer checks on the corrected sample, 40 mocks a kind (80 for KA1) in place of 100 (200)
cd "$(dirname "$0")"
B=$(cd ../../../_external_data/mss1_blind; pwd)
until grep -q "QUEUE3 DONE" $B/queue3.log; do sleep 20; done
export MSS1B_TMP=$B/rbs1_cor MSS1B_LM=$B/lm_cor.npy OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
nice -n 5 python3 -B rbs1_checks.py
echo QUEUE4 DONE
