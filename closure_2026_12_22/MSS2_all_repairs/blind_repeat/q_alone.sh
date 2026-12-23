#!/bin/bash
# each repair alone, from the published sample (one process), started when the main RBS1 rows were done
B=../../../_external_data/mss2_blind; export MSS2_NP=1 MSS2_SHORT=1 MSS2_NRAND=20
until grep -q "QMAIN2 DONE" $B/q_main2.log; do sleep 5; done
for c in pub r1 r2 r4; do ./run.sh $c rs rr kp kh kn lh lu; done
# R6 alone: published sample with 60 random points
MSS2_NRAND=60 TAG=_r6 ./run.sh pub lh lu
echo QALONE DONE
