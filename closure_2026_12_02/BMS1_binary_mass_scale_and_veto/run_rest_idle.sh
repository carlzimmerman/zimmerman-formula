#!/bin/bash
# BMS1: Part B veto, Part A propagation + headline, twin B (+ mutant), one at a time, VET1 idle gate (D7).
cd "$(dirname "$0")"
export VET1_FIT_GATE=idle
R=../../dr4_push_2026_11_05/DP3_release_day/release_2026_12_02
mkdir -p partb_dr4
git -C ../.. show origin/main:dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/pipeline_dr4.log > partb_dr4/pipeline_dr4_committed.log
python3 -B bms1_veto.py --catalog $R/wide_binaries_dr4.csv --flags ../../real_research/data/widebinaries/dr4_extract/nss_ids/nss_multiplicity_ids.fits --ref-log partb_dr4/pipeline_dr4_committed.log --work partb_dr4 > partb_dr4.out 2>&1; echo "rc=$?" >> partb_dr4.out
python3 -B bms1_propagate.py --scale partA_dr4.json --work partA_prop_dr4 > partA_prop_dr4.out 2>&1; echo "rc=$?" >> partA_prop_dr4.out
python3 -B bms1_headline.py --prop partA_prop_dr4/propagation.json --out headline_dr4.json --tag "DR3 sigma_fit, 0.020 floor; DR4 mass calibration" >> partA_prop_dr4.out 2>&1
python3 -B bms1_veto.py --twin --work twin_b > twin_b.out 2>&1; echo "rc=$?" >> twin_b.out
BMS1_MUTATE=2 python3 -B bms1_veto.py --twin --work twin_b_mutant > twin_b_mutant.out 2>&1; echo "rc=$?" >> twin_b_mutant.out
echo ALLDONE
