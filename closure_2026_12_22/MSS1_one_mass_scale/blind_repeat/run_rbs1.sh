#!/bin/bash
# usage: run_rbs1.sh tag array stages...
cd "$(dirname "$0")"; B=../../../_external_data/mss1_blind; T=$B/rbs1_$1; mkdir -p $T
export MSS1B_TMP=$(cd $T; pwd) MSS1B_LM=$(cd $B; pwd)/lm_$2.npy OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
shift 2; for s in "$@"; do nice -n 5 python3 -B copy_rbs1.py $s >> $T/log.txt 2>&1 || exit 1; done
