#!/bin/bash
# all lens sets of CRD1: the voting one on the full 5 x 5 grid of star-mass shifts, the rows on the single shifts (enough inside 0.3 Mpc, FTC1 D1); 12 at a time
cd "$(dirname "$0")"; L=../../_external_data/crd1/logs; A="0:0,0.2:0,0.4:0,0.6:0,-0.2:0"; B="0:0.2,0:0.4,0:0.6,0:-0.2,stored"
( for f in canonical alt; do
  for s in "$A" "$B" "-0.2:-0.2,-0.2:0.2,-0.2:0.4,-0.2:0.6" "0.2:-0.2,0.2:0.2,0.2:0.4,0.2:0.6" "0.4:-0.2,0.4:0.2,0.4:0.4,0.4:0.6" "0.6:-0.2,0.6:0.2,0.6:0.4,0.6:0.6"; do echo "$f 20 mean $s"; done
  for r in "12.5 mean" "30 mean" "20 0.5" "20 1" "20 meancut"; do echo "$f $r $A"; echo "$f $r $B"; done
done ) | xargs -P 12 -L 1 nice -n 10 python3 -B -W ignore crd1_lens.py >> $L/lens.log 2>&1
echo done >> $L/lens.log
