#!/bin/bash
# the added rows and each repair alone (one process); pairs tables of LVM1 are deleted after use
B=../../../_external_data/mss2_blind; export MSS2_NP=1 MSS2_SHORT=1
for c in f0 old idx cat dex10; do ./run.sh $c rs rr kp kh kn lh lu; done
for c in dex07; do ./run.sh $c rs rr; done
for c in gr; do ./run.sh $c rs rr kp kh; done
for c in pub r1 r2 r4; do MSS2_NRAND=20 ./run.sh $c rs rr kp kh kn lh lu; done
# R6 alone: published sample with 60 random points
mkdir -p $B/knd1_pub_r6 && cp $B/knd1_pub/nmotion.json $B/knd1_pub_r6/ && TAG=_r6 ./run.sh pub lh lu
echo QROWS DONE
