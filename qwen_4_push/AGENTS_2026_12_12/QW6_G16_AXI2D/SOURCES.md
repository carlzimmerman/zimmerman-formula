# QW6_G16_AXI2D · SOURCES (every record file read, with the commit pin of its last change)

Commit pins are `git log -1 -- <path>` at run time (branch main, 2026-12-12). Files marked UNTRACKED were present in
the worktree but never committed; they are cited as worktree files, not record files. Nothing here was edited.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

## Wave documents

- `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` — 393f0a9049
- `qwen_4_push/AGENTS_2026_12_12/FINAL_CLOSURE_2026_12_12.md` — 3598aa54e3
- `qwen_4_push/neon_suggestions/01_BREAK_THE_14_OF_17_CEILING.md` — UNTRACKED (worktree; N3, the lane's source)
- `qwen_4_push/neon_suggestions/03_NEXT_DISPATCH_QUEUE.md` — UNTRACKED (worktree; lane 1)
- `qwen_4_push/AGENTS_2026_12_12/WAVE5_STATUS.md`, `WAVE5.md` — read for lane status; no number used.

## The record's F[C,Q] (the model)

- `astra_63_push/THEORY.md` — fbb4b0d5be. The non-held local system (N1)-(N4), the `F[C,Q]` split and its Euler
  equation (N5), `W(p) = -|p| - log(1-|p|)`, the held limit, and the 99 % certificate. The 1D equations used verbatim
  in FROZEN_CRITERIA section 2.
- `closure_2026_12_11/SRA1_static_reduction_from_action/VERDICT.md` — read for the static action reduction and the
  law's function; no equation of the lane's M1/M2 is taken from it beyond the record's own `mu_law(x)=x/(1+x)`.
- `qwen_4_push/AGENTS_2026_12_12/QW5_INNER_MATCH/FROZEN_CRITERIA.md` (4ddab68c5b) and `REPORT.md` — the frozen
  1D member, `u_m = 0.20 x_ta`, the record's fitted charge, the six cells. Read-only input for control C3.
- `qwen_4_push/AGENTS_2026_12_12/QW5_INNER_MATCH/QW5_INNER_MATCH_results.json` — 183b5fcafa. The stored
  `C(0.8 x_ta)`, `C(x_ta)` per cell used by C3.
- `qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_STATIONARY/scripts/qw5cs_common.py` — 29de2a82b8. `cell()`,
  `charge_factory()`, `STORED`, `MU_BENCH` imported read-only for C3. This module in turn reads
  `closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout_eval.py`, `rgk1_layout.npz`,
  `astra_63_push/compensated_results.json`, `astra_63_push/compensated.json` (record files, read-only).

## The exact 2D field and the pulsar data (PSR1)

- `closure_2026_12_07/PSR1_pulsar_line_of_sight_accelerations/psr1_field.py` — ee61cf9023. `Grid`, `solve`,
  `census_density` (McMillan 2017 thin/thick/bulge/HI/H2), `A0_SI`, `G`, `ACC`, `R0`: imported read-only for the
  baryon model, the Newton field and the exact AQUAL field. The lane's own M1 smoothing/gravity/grade is new code.
- `closure_2026_12_07/PSR1_pulsar_line_of_sight_accelerations/psr1_eval.py` — ee61cf9023. `delta_a()` (the
  line-of-sight projection, `n` from the Sun, positive away from the Sun): imported read-only, wrapped for z<0 by
  mirror symmetry in `axi2d_common.field_dict_for_eval`.
- `closure_2026_12_07/PSR1_pulsar_line_of_sight_accelerations/psr1_measured.csv` — 6316ddb8ed. The 55 measured rows.
- `closure_2026_12_07/PSR1_pulsar_line_of_sight_accelerations/psr1_positions.csv` — the positions, distances, errors
  and `kept` flags (53 kept rows). Read-only.
- `closure_2026_12_07/PSR1_pulsar_line_of_sight_accelerations/psr1_fields/H_M117__mcm.npz`, `L_canonical__mcm.npz`
  — read for the record's round-halo and exact-field comparators (commit of the lane ee61cf9023).

## G16 anchors, the vertical force and the pulsar record

- `closure_2026_12_08/RKZ4_vertical_force_radial_profile/RKZ4_CRITERIA.md` — 6b540442d7. The 43-row K_z table use,
  E1/E2 errors, R_i = 8.122 - (R0-R).
- `real_research/data/mw_kz11_bovyrix2013_table3.tsv` — f33d4e86a9. Bovy & Rix 2013 Table 3 (43 rows).
- `campaign_fresh_gravity/CFG514_directional_milky_way/README.md` — 68494b0bf4. The record's exact-field K_z at R0
  (90.0 / 94.8 Msun/pc^2), measured 66.4 +- 2.2, the flat-vs-round MUTATE, and the directional flattening numbers.
- `closure_2026_12_08/DPS1_donlon2025_new_pulsars_g16/RESULT.md` — 839bb18b24. Read for the G16-P datum statement;
  its catalogue values are outside the repository (the lane states the absence; uses no DPS1 number).
- `closure_2026_12_08/PRX1_open_row_preregistration/PRX1_ADDENDUM_A1_FRD1_AND_G16_RULE.md` — 9191ed2833. G16-P and
  the survivor rule.
- `qwen_4_push/AGENTS_2026_12_12/QW5_GATE_PATHS/REPORT.md` — the G16 row: exact-field reading 2.0 errors (canonical)
  / 3.9 (alt) from the K_z row; pulsars 1.9-4.8 sigma.

## G12 / LFL1 / DESI DR2 III

- `closure_2026_11_28/LFL1_like_for_like_milky_way/FROZEN_CRITERIA.md` and `RESULT.md` — 8085f60556. The bands at
  R0/20/30/40/50/60 kpc, the vector label rule, the DR3 rehearsal.
- `closure_2026_11_11/DW1_desi_dr2_mw_mass/RESULT.md` and `dw1_results.json` — 21748e1d74. The 13-point DESI DR2 III
  enclosed-mass table, M(<80) = 6.36 +- 0.50 e11, the A=1 predictions, the one-amplitude fit chi2/dof 0.26/0.22,
  A* = 1.325 +- 0.035 / 1.145 +- 0.033, item-35 amplitude ranges.
- `closure_2026_11_25/SBP1_seal_paper/SBP1_lcdm_inputs.json` — read indirectly through PSR1's copied LFL1 functions;
  no new number.

## Lane-local read-only inputs

- `qwen_4_push/AGENTS_2026_12_12/QW6_G16_AXI2D/FROZEN_CRITERIA.md` — c942a20497 (this lane, committed alone first).

## Files the lane wrote (for the parent's rerun)

`scripts/axi2d_common.py`, `scripts/axi2d_run.py`, `scripts/axi2d_strict.py`, `scripts/axi2d_twins.py`;
`QW6_G16_AXI2D_RUN.out`, `QW6_G16_AXI2D_results.json`, `QW6_G16_AXI2D_TWINS.out`, `QW6_G16_AXI2D_twins.json`;
`twins/T1_flatten_to_1d/`, `twins/T2_drop_carrier/`, `twins/T3_swap_footings/`, `twins/controls/C1_base/`,
`twins/controls/C2_carrier_present/`, `twins/controls/C3_canonical/`;
`REPORT.md`, `DEPARTURES.md`, `SOURCES.md`.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
