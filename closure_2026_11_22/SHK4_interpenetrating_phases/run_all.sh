#!/bin/sh
# SHK4: every arm after BASE and k_th, six chains (<= 6 processes; chain 1 starts after the canonical 10.45 MAIN run, logged in run_probe_main_c1045.txt).
( while kill -0 41461 2>/dev/null; do sleep 5; done; ./run_arm.sh main canonical S1 400 9.4 11.5; ./run_arm.sh main canonical S2 400 9.4 10.45 ) > run_chain1.txt 2>&1 &
( ./run_arm.sh main alt S1 400 9.4 10.45 11.5; ./run_arm.sh main alt S2 400 9.4 10.45 ) > run_chain2.txt 2>&1 &
( ./run_arm.sh mu canonical S1 400 9.4 10.45; ./run_arm.sh mu alt S1 400 9.4 10.45 ) > run_chain3.txt 2>&1 &
( ./run_arm.sh mp canonical S1 400 9.4 10.45; ./run_arm.sh mp alt S1 400 9.4 10.45 ) > run_chain4.txt 2>&1 &
( ./run_arm.sh ma canonical S1 400 9.4 10.45; ./run_arm.sh ma alt S1 400 9.4 10.45 ) > run_chain5.txt 2>&1 &
( ./run_arm.sh main canonical S1 200 9.4 10.45 11.5; ./run_arm.sh main alt S1 200 9.4 10.45 11.5 ) > run_chain6.txt 2>&1 &
wait
