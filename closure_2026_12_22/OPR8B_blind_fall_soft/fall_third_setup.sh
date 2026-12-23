#!/bin/bash
# OPR8B third reading: MGP1's blind program, its functions unedited, copied to a working folder $1 with the true area (2,680) and MSS1's blind masses. Run from the lane folder after ". ./env.sh". Adopts nothing.
set -e
H="$PWD"; R="$(cd ../.. && pwd)"; B="$R/closure_2026_12_22/MGP1_many_galaxy_pairs"; mkdir -p "$1"; cd "$1"
for f in load dens fit sim pairs replay D r1; do cp "$B/blind/$f.py" .; done; cp "$B/corrected/blind/swap.py" .
sed -i '' "s#REPO/_external_data/#$R/_external_data/#" load.py; sed -i '' "s/3833/2680/" sim.py dens.py
[ -f sim.npy ] || python3 -B load.py; python3 -B swap.py "$R/_external_data/mss1_blind/lm_cor.npy"
python3 -B pairs.py; python3 -B sim.py; python3 -B D.py; python3 -B r1.py; python3 -B "$H/fall_third.py" data
