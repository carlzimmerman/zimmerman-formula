#!/bin/bash
# RFF1: every output of the lane, both footings. Run from this folder.
set -e
rm -rf __pycache__
for f in canonical alt; do
  for p in lapse separatrix charge jump symbol sabotage; do
    python3 -B rff1.py $p $f > rff1_${p}_$f.out 2>&1
  done
  python3 -B rff1_check2.py $f > rff1_check2_$f.out 2>&1
done
python3 -B lean_check.py > lean_check.out 2>&1
