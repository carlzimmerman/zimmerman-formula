#!/bin/bash
# FHK1 program J: mock families, then the four required sabotages, one core.
cd "$(dirname "$0")"
python3 -I -B fhk1_nsj.py mocks > fhk1_nsj_mocks_none.log 2>&1
for s in S1 S2 S3 S5; do FHK1_SAB=$s python3 -I -B fhk1_nsj.py mocks > fhk1_nsj_mocks_$s.log 2>&1; done
