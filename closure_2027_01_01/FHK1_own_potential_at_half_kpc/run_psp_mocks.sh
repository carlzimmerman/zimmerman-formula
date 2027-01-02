#!/bin/bash
# FHK1 program P: gate mocks then sabotages (N = 130,000 from the count-only step), one core.
cd "$(dirname "$0")"
python3 -I -B fhk1_psp.py gate 130000 > fhk1_psp_gate.log 2>&1
python3 -I -B fhk1_psp.py sab 130000 > fhk1_psp_sab.log 2>&1
