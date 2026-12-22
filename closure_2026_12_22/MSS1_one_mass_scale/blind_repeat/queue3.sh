#!/bin/bash
# hosts with flag -1 only, corrected and as published
cd "$(dirname "$0")"
B=$(cd ../../../_external_data/mss1_blind; pwd)
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
until grep -q "QUEUE2 DONE" $B/queue2.log; do sleep 20; done
python3 -B - $B <<'P'
import sys, numpy as np
B=sys.argv[1]; f=np.load(B+"/match.npz")["fl"]
for a,b in (("cor","m1cor"),("pub","m1pub")):
    x=np.load(B+"/lm_%s.npy"%a).copy(); x[f!=-1]=0; np.save(B+"/lm_%s.npy"%b,x)
P
for t in m1cor m1pub; do ./run_knd1.sh $t $t cor prep; MSS1B_TMP=$B/knd1_$t nice -n 5 python3 -B nmotion.py 200; done
echo QUEUE3 DONE
