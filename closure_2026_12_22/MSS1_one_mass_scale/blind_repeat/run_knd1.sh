#!/bin/bash
# usage: run_knd1.sh tag hosts_array weighed_array stages...   (arrays: pub cor f0 phot)
cd "$(dirname "$0")"; B=../../../_external_data/mss1_blind; T=$B/knd1_$1; mkdir -p $T
export MSS1B_TMP=$(cd $T; pwd) MSS1B_LM=$(cd $B; pwd)/lm_$2.npy MSS1B_LMW=$(cd $B; pwd)/lm_$3.npy OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
shift 3; for s in "$@"; do nice -n 5 python3 -B copy_knd1.py $s || exit 1; done
