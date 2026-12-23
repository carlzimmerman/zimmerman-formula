#!/bin/bash
# the rest of the added rows (one process), started when KND1's rows of the main sample were done
B=../../../_external_data/mss2_blind; export MSS2_NP=1 MSS2_SHORT=1
until grep -q "QMAIN1 DONE" $B/q_main1.log; do sleep 5; done
./run.sh gr rs rr kp kh; ./run.sh dex07 rs rr
for c in dex10 cat; do ./run.sh $c rs rr kp kh kn lh lu; done
echo QTHIRD DONE
