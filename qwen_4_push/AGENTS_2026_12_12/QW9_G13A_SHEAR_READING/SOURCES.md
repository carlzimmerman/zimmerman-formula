# SOURCES — QW9_G13A_SHEAR_READING

Every record file this lane read, with the commit that contains it (`git log -1 --date=short -- <path>`,
read 2026-12-13 on branch `main`). All paths are repo-relative; the lane holds no copy of any record
file and wrote none. Read-only everywhere outside its own folder. No network.

## House rules and governing files

| file | commit | pin date |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | `393f0a9049` | 2026-12-11 |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5.md` | `6dfecff195` | 2026-12-12 |
| `closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md` (G13a row, D13-B, §1(b), §1(c), §9) | `c80879dc2c` | 2026-12-08 |
| `closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md` (G13a row; tally) | `e2ea58155d` | 2026-12-08 |
| `qwen_4_push/AGENTS_2026_12_12/QW10_CLOSURE_MACHINE.md` (the G13a → SHEAR_ESTIMATOR successor line; word menu PASS / NO-DATA) | `b66be59a40` | 2026-12-13 |
| `qwen_4_push/AGENTS_2026_12_12/IMPOSSIBILITY_SCOPE_2026_12_13.md` §4 ("G13a's pass is |Z| <= 2 in both h cells on D13-B") | `2142bfeebb` | 2026-12-13 |
| `qwen_4_push/AGENTS_2026_12_12/FINAL_CLOSURE_2026_12_12.md` (G13a data-decided line; tally 12/17) | `2142bfeebb` | 2026-12-13 |

## The row's own stack and the Z definition with the h cells

| file | commit | use |
|---|---|---|
| `rebuild_2026_10_22/X7_cluster_core_significance/x7_measure.py` | `b1a2ffcb6b` | `HS = {"h070": 0.70, "h0672": 0.672, "h0686": 0.686}`, `HX = ("h0672","h0686")`; `Sigma_crit` per h cell |
| `rebuild_2026_10_22/ZN1_zooms_to_z0/zn1_grade.py` | `211652848c` | `HH = ("h0672","h0686")`; the grader that produces the cells |
| `rebuild_2026_10_22/ZN4_cluster_resolution/zn4_grade.py` | `beb7848376` | ZN4's grader text (GS4 gas +0.005) |
| `rebuild_2026_10_22/ZN4_cluster_resolution/zn4_results.json` | `beb7848376` | the canonical G-OUT-M3 cells (meas 1.559642, pred 1.040287, s 0.117817; h0672) rebuilt exactly here (K0) |
| `closure_2026_11_19/RT20_red_team_outer_cluster_shear/RESULT.md` | `4e011ca167` | the sample/band/weights description; the 2.06-3 Mpc bin 39.2 ± 3.8 vs form B 22.6; the literature pointers |
| `closure_2026_12_09/KLC1_kids_legacy_cluster_outer_shear_g13a/KLC1_CRITERIA.md` | `6a678d06bc` | independence §1 ("a deeper release, not an independent survey"; "none is on disk"); the grader/redirect protocol; the six variants |
| `closure_2026_12_09/KLC1_kids_legacy_cluster_outer_shear_g13a/RESULT.md` | `922bbc419f` | Legacy cells +3.663/+3.379 and +3.662/+3.378; variants; K0-K2, MUTATE, Lean; "It does not say an independent survey has spoken" |
| `closure_2026_12_09/KLC1_kids_legacy_cluster_outer_shear_g13a/klc1.json` | `922bbc419f` | stored cells (meas/pred/s/Z, both footings), the six variants, the KiDS-1000 stored Z per footing |
| `closure_2026_12_08/CSC1_cluster_shear_joint_corner/RESULT.md` | `caa3c3070a` | the generous corner +2.064/+1.968/+1.751/+1.673; NOT EVALUABLE (K0c); D_M 3.16 |
| `closure_2026_12_09/RAW13_g13a_raw_cluster_shear/RESULT.md` | `fa43bae801` | V1 +1.32/+1.14; NOT EVALUABLE (K1 slope) |
| `closure_2026_12_09/RAW13b_g13a_slope_and_emissivity/RESULT.md` | `8888e6be4c` | APEC PRIMARY +2.069/+1.852 / +1.733/+1.534; slope control fails |
| `closure_2026_12_10/FXG13_g13a_fix/A6/RESULT.md` | `e93672891b` | NO ASSUMPTION CHANGES THE WORD; best within-record +3.944/+3.632 |
| `closure_2026_12_10/VG13_verify_g13a_flip/RESULT.md` | `b10b0738cc` | own_mis +2.008716 (canonical FAILS) / +1.962479 (alt); "A is a fitted constant" |
| `qwen_4_push/AGENTS_2026_12_12/QW5_CLUSTER_U_DYN/REPORT.md` | `2589cd6c97` | U-shape +0.551/+0.328; NO-GO (scoped); alpha_req/hold; f_need |

## The independent-survey lanes

| file | commit | use |
|---|---|---|
| `closure_2026_11_19/ESH1_erass1_independent_shear_outer/RESULT.md` | `768a59bc5b` | 63 eRASS1 clusters on HSC-SSP S19A (41 in M3's gas range); level +0.239/+0.252 dex (Z +8.6/+9.1); shape PASSES; diagonal errors |
| `closure_2026_11_19/ESH1_erass1_independent_shear_outer/esh1_results.json` | `768a59bc5b` | the stored cells used for the level/shape Z and the algebra |
| `closure_2026_11_19/CAG4_blind_erass1_hsc_amplitude/RESULT.md` | `768a59bc5b` | the blind twin of ESH1; NOT EVALUABLE (K2 by 0.003 dex); read STILL FAILS both levels |
| `closure_2026_11_19/OCS1R_blind_independent_outer_shear/FROZEN_CRITERIA.md` | `4e011ca167` | ACT DR5 / Planck PSZ2 × HSC-Y3 samples and bands |
| `closure_2026_11_19/OCS1R_blind_independent_outer_shear/RESULT.md` | `4e011ca167` | Z_out ranges; diagonal errors; "ACT has no published cluster list" |
| `closure_2026_11_19/OCS1R_blind_independent_outer_shear/ocs1r_results.json` | `4e011ca167` | the four stored cells per dataset (Planck, ACT) |
| `closure_2026_11_19/SPL1_outer_shape_high_sn_stacks/RESULT.md` | `768a59bc5b` | AMICO × KiDS-DR3 PASSES (+0.029, Z +0.95); AMICO × KiDS-1000 and DES Y1 redMaPPer STILL FAILS |
| `closure_2026_11_19/CAG2_per_cluster_lensing_amplitude/RESULT.md` | `768a59bc5b` | per-cluster mass ratio; combined +0.004 to +0.029 ± 0.011; XXL × HSC undecided |
| `closure_2026_11_19/SHP20_outer_profile_shape/RESULT.md` | `768a59bc5b` | the HSC key built on OCS1's chain (read to confirm it is not a new dataset) |
| `closure_2026_11_19/LEAD_CALL_2026-11-19.md` | **untracked** | read for orientation only (see DEPARTURES D8); no number or quote from it is used |

## The like-for-like side (beside-lines, not moved)

| file | commit | use |
|---|---|---|
| `closure_2026_12_08/HSB1_hydrostatic_bias_g13a/RESULT.md` | `397a3c4402` | like-for-like CANNOT BE DECIDED WITH DATA IN HAND on both footings; the LCDM Z values on the KiDS-1000 stack |
| `closure_2026_12_08/LFX1_like_for_like_fail_ledger/RESULT.md` | `b868fad7d1` | LCDM's column −1.09/−1.30 (h 0.672/0.686) at (1−b) = 1; FORM B ONLY by decision |

## Read for orientation, no number used

`qwen_4_push/AGENTS_2026_12_11/WAVE_STATUS.md`, `qwen_4_push/AGENTS_2026_12_12/MASTER_CARD_2026_12_12.md`,
`qwen_4_push/AGENTS_2026_12_12/HANDOFF_2026_12_13.md`, `qwen_4_push/AGENTS_2026_12_12/VICTORY_CASE_2026_12_13.md`,
`qwen_4_push/AGENTS_2026_12_12/QW9_G15_DR4_LANDING/FROZEN_CRITERIA.md` (format precedent for this lane's
criteria file), `astra_63_push/AUDIT.md` (the G-OUT-M3 provenance note), `qwen_4_push/AGENTS_2026_12_12/WAVE5_STATUS.md`.

## Files this lane created (all in this folder; no record file touched)

`FROZEN_CRITERIA.md` (`190454f247`, clarification `d2726c7334`), `REPORT.md`, `DEPARTURES.md`,
`SOURCES.md`, `se_scan.py` → `se_scan.out`/`.json`, `se_candidates.py` + `se_candidates.json` →
`se_candidates.out`/`se_candidates_checked.json`, `se_label.py` → `se_label.out`/`.json`,
`se_absence.py` → `se_absence.out`/`.json`, `se_results.py` → `QW9_G13A_SHEAR_READING_results.json`,
`se_check.py` → `se_check.json` + `se_check_run.txt`, `twins/T1..T6` + `twins/run_twins.py` → `twins.out`,
`controls/run_controls.py` + `controls/C1..C3/results.json` → `controls.out`. The per-script run logs
(`se_*_run.txt`, `twins_run.txt`, `controls_run.txt`) are byte copies of the `.out` files and stay in
`_scratch`/the worktree, **not committed**; the `.out` files are the captures.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;
changes no gate word.
