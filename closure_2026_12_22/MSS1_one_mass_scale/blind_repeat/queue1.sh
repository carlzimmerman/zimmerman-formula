#!/bin/bash
# everything of KND1 and RBS1, one after the other (each step uses at most two processes)
cd "$(dirname "$0")"; B=$(cd ../../../_external_data/mss1_blind; pwd); export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
nm(){ MSS1B_TMP=$B/knd1_$1 MSS1B_LM=$B/lm_pub.npy nice -n 5 python3 -B nmotion.py 200; }
./run_knd1.sh cor cor cor prep headline
./run_knd1.sh hosts cor pub prep headline
./run_knd1.sh weighed pub cor prep headline
./run_rbs1.sh pub pub real
./run_rbs1.sh cor cor sample real robust
nm pub; nm cor
./run_knd1.sh f0 f0 cor prep headline
./run_knd1.sh phot phot phot prep headline
./run_rbs1.sh f0 f0 sample real
./run_knd1.sh cor cor cor controls rows extras
echo QUEUE1 DONE
