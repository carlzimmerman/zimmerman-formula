#!/bin/bash
# LVM1, after queue1 has written the speeds' N. usage: queue2.sh
cd "$(dirname "$0")"
B=$(cd ../../../_external_data/mss1_blind; pwd)
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
lv() {   # tag array file-with-N
  mkdir -p $B/lvm1_$1
  export MSS1B_TMP=$B/lvm1_$1 MSS1B_LM=$B/lm_$2.npy MSS1B_N=$3
  for s in hosts pairs controls unseal checks; do
    nice -n 5 python3 -B copy_lvm1.py $s >> $B/lvm1_$1/log.txt 2>&1 || echo FAILED $1 $s
  done
  echo done $1
}
lv pub pub ""
python3 -B handn.py cor && lv cor cor $B/handn_cor.json
lv cor_oldN cor ""
MSS1B_TMP=$B/knd1_f0 nice -n 5 python3 -B nmotion.py 200
python3 -B handn.py f0 && lv f0 f0 $B/handn_f0.json
echo QUEUE2 DONE
