#!/bin/bash
# R6 alone, R5's switch, and R4 alone (one process), after the added rows of q_rows.sh
B=../../../_external_data/mss2_blind; export MSS2_NP=1 MSS2_SHORT=1
until grep -q "QROWS STOPPED" $B/q_rows.log; do sleep 3; done
MSS2_NRAND=60 TAG=_r6 ./run.sh pub lh
mkdir -p $B/lvm1_pub_r5old; ln $B/lvm1_pub_r6/hosts.npz $B/lvm1_pub_r6/pairs.npz $B/lvm1_pub_r5old/
python3 -B -c "import json;b='$B/';n=json.load(open(b+'knd1_pub/nmotion.json'));n['N_HAND']['headline']=n['OLD'];json.dump(n,open(b+'lvm1_pub_r5old/n_old.json','w'))"
export MSS2_N=$(cd $B; pwd)/knd1_pub/nmotion.json; TAG=_r6 ./run.sh pub lu
export MSS2_N=$(cd $B; pwd)/lvm1_pub_r5old/n_old.json; TAG=_r5old ./run.sh pub lu
unset MSS2_N; MSS2_NRAND=20 ./run.sh r4 rs rr kp kh kn lh lu
echo QFOURTH DONE
