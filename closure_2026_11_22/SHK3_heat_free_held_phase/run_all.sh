#!/bin/sh
# SHK3: every arm after BASE and k_th, six parallel chains (<= 6 processes). Logs run_chain<n>.txt.
( ./run_arm.sh main canonical S1 400 9.4 10.45 11.5 ) > run_chain1.txt 2>&1 &
( ./run_arm.sh main alt S1 400 9.4 10.45 11.5 ) > run_chain2.txt 2>&1 &
( ./run_arm.sh c1 canonical S1 400 9.4 10.45 11.5; ./run_arm.sh c1 alt S1 400 9.4 10.45 11.5 ) > run_chain3.txt 2>&1 &
( ./run_arm.sh mu canonical S1 400 9.4 10.45; ./run_arm.sh mu alt S1 400 9.4 10.45; ./run_arm.sh md canonical S1 400 9.4 10.45; ./run_arm.sh md alt S1 400 9.4 10.45 ) > run_chain4.txt 2>&1 &
( ./run_arm.sh main canonical S1 200 9.4 10.45 11.5; ./run_arm.sh main alt S1 200 9.4 10.45 11.5 ) > run_chain5.txt 2>&1 &
( ./run_arm.sh main canonical S2 400 9.4 10.45; ./run_arm.sh main alt S2 400 9.4 10.45; ./run_arm.sh c1 canonical S2 400 9.4 10.45; ./run_arm.sh c1 alt S2 400 9.4 10.45 ) > run_chain6.txt 2>&1 &
wait
