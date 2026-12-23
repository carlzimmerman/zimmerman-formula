#!/bin/bash
# all simulated samples of lgl1_sim.py, one after another; output lgl1_sim.out
cd "$(dirname "$0")"; : > lgl1_sim.out
for a in "0 2650 -11" "0.1 2650 -11" "0.2 2650 -11" "0 3000 -11" "0 2650 -10.8" "0 2650 -11.3"; do for ax in 0 1 2; do python3 -W ignore -B lgl1_sim.py $ax $a >> lgl1_sim.out 2>&1; done; done
echo done >> lgl1_sim.out
# nothing within 0.7 dex (a row); output lgl1_sim_iso0.7.out
: > lgl1_sim_iso0.7.out
for no in 0 0.1; do for ax in 0 1 2; do LGL1_ISO=0.7 python3 -W ignore -B lgl1_sim.py $ax $no >> lgl1_sim_iso0.7.out 2>&1; done; done
