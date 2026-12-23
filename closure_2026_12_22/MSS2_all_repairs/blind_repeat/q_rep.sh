#!/bin/bash
# published masses, labels and rule, earlier seeds: must give the earlier blind numbers back
export MSS2_SEED0=1 TAG=_rep MSS2_NRAND=20 MSS2_NON=1
./run.sh pub rs rr kp kh lh lc lu; echo QREP DONE
