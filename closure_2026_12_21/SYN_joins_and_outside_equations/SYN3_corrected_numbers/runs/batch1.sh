#!/bin/bash
# SYN3 batch: each lane first as stored, then with OCR1C's repaired Cepheid file. Two processes at most.
cd "$(dirname "$0")/../../../.." ; T=closure_2026_12_21/SYN_joins_and_outside_equations/SYN3_corrected_numbers; B=deepseek_push/AGENTS_2026_12_21_DR4_SWING
SW=closure_2026_12_02/OCR1_outer_curve_cepheids_rrlyrae/ocr1_dc_dr4_prexm.json=closure_2026_12_21/OCR1C_corrected_parallax_gate/ocr1c_clean5_file.json
for x in A0V1:${B}8/A0V1_a0_vote_dr4_probes/a0v1_run.py MWSR1:${B}7/MWSR1_radial_state_law_dr4/mwsr1_run.py MWSR2:${B}9/MWSR2_p_across_12_curves/mwsr2_run.py G12R1:${B}6/G12R1_curve_regrade/g12r1_run.py OUT1:${B}9/OUT1_outer_tracer_reconciliation/out1_run.py; do
  n=${x%%:*}; s=${x#*:}
  python3 -B $T/syn3_rerun.py ${n}_stock $s > $T/runs/${n}_stock.log 2>&1 &
  python3 -B $T/syn3_rerun.py ${n}_clean5 $s $SW > $T/runs/${n}_clean5.log 2>&1
  wait
done
