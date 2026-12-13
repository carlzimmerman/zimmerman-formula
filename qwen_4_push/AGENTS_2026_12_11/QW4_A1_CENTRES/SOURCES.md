# QW4_A1_CENTRES · SOURCES — every record file read, with its commit pin

Lane QW4_A1_CENTRES, qwen_4_push wave 2026-12-11. Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled. Pins are `git log -1 --format=%h -- <path>` on branch main;
the Lean sources carry the SHA-256 recorded by `build_qw4a1.py` in `qw4a1_anchors.out` (before = after).

## The question and the wave

| file | commit |
|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | 393f0a9049 |
| `qwen_4_push/instructions_from_claude/01_OPEN_QUESTIONS.md` (A1) | 2e87fa3096 |
| `qwen_4_push/instructions_from_claude/02_SETTLED_DO_NOT_REDO.md` | 2e87fa3096 |

## The anchors

| file | commit |
|---|---|
| `closure_2026_12_11/MMR1_missing_mass_ratio/` (RESULT.md, A1_RESULT.md, mmr1_main.json, mmr1_clusters.json, mmr1_clusters.out, FROZEN_CRITERIA.md) | 6e95a92327 |
| `closure_2026_12_11/SLX1_strong_lens_fdm/` (RESULT.md) | 5ae71b2c0d |

## The action, its static reduction, and the spine

| file | commit |
|---|---|
| `closure_2026_12_11/SRA1_static_reduction_from_action/` (VERDICT.md, SRA1_DESIGN.md, FROZEN_CRITERIA.md, SRA1_Defs.lean) | 1897c6f44e |
| `closure_2026_12_11/TPS1_two_potential_static/` (VERDICT.md) | 1165c5e576 |
| `closure_2026_12_11/SLP1_radial_slip/` (VERDICT.md, build_slp1.py — the build pattern copied) | 5e1eaeef71 |
| `closure_2026_12_10/DRV1_derivation_spine/` (RESULT.md, A22) | d1ed594f3e |
| `closure_2026_12_10/FPC1_first_principles_chain/` (RESULT.md, FPC1_A5.lean named only) | d1ed594f3e |
| `fable_independent_2026/lean_2026/BHS1/Variations.lean` | SHA-256 `02ce4896d8b10808399fddf1e42db462e6304603f10a82625b6e30ba93ce5e87` |
| `fable_independent_2026/lean_2026/BHS1/Covariant.lean` | SHA-256 `0eaa126dbec108768e9a38a63ca839cc351599770153075834427e68000c9af0` |

## The settled negatives (read for the map's verdicts)

| file | commit |
|---|---|
| `closure_2026_12_10/FXG13_g13a_fix/` (RESULT.md, A4/, A5/, A6/RESULT.md, fxg13a6.out) | 15b34ad998 |
| `closure_2026_12_10/FDP1_field_depletion_cost/` (RESULT.md, A1/RESULT.md, A2/RESULT.md) | 35a2a6c817 |
| `closure_2026_12_11/CCC1_core_concentrated_cold/` (RESULT.md) | 97a08d0ad6 |
| `closure_2026_12_11/STV1_velocity_keyed_stiffness/` (RESULT.md) | f5c66c9c72 |
| `closure_2026_12_10/OSP2_local_density_key_overlap/` (RESULT.md) | 670292cbce |
| `closure_2026_11_08/PJ1_potential_gated_jeans/` (RESULT.md) | fed6098f3c |
| `closure_2026_12_10/CTS1_clock_time_stiffness_regrade/` (VERDICT.md) | 3576474ca8 |
| `closure_2026_12_10/TKS1_theta_keyed_stiffness/` (VERDICT.md) | a208b6d2c0 |
| `closure_2026_12_10/FLK1_flat_expansion_keys/` (VERDICT.md) | 83e292fb9b |
| `closure_2026_12_10/EGR1_expansion_gradient_regulator/` (VERDICT.md) | c5a205772e |
| `closure_2026_12_10/SHL1_shell_switch_relaxation/` (VERDICT.md) | 3aa5594cad |
| `closure_2026_12_10/HCK1_held_clock_p18/` (RESULT.md) | 3c9a137423 |
| `closure_2026_12_10/LSM1_screen_length_mechanism/` (RESULT.md) | ba0e2fa0fd |
| `closure_2026_12_10/SKY1_screen_from_the_action/` (RESULT.md) | 6bd557d02d |
| `closure_2026_12_10/NGX1_single_law_no_go/` (RESULT.md) | da87d56bf2 |
| `closure_2026_11_28/JCL1_joint_closure_statement/` (JOINT_CLOSURE_STATEMENT.md, section 9) | 05e0721a71 |
| `closure_2026_12_11/MKV1_muk_census_verify/` (RESULT.md, C1-C10, the mu candidates) | 4db2d43d33 |

## The record's own local system and the carrier

| file | commit |
|---|---|
| `astra_63_push/CLOSURE.md` | 6d19b7f2a9 |
| `astra_63_push/THEORY.md` (the local equations, the 99 % bound, the mu R >= 200 benchmark) | fbb4b0d5be |
| `astra_63_push/Supply.lean` | 74fbabafbb |
| `astra_63_push/compensated_results.json` | 74fbabafbb |
| `qwen_4_push/AGENTS_2026_12_11/QW4_CARRIER_BUILD/` (REPORT.md, FROZEN_CRITERIA.md, results JSON) | 89f8dce588 |

## This lane's own files (not record inputs)

`FROZEN_CRITERIA.md` (50ee7d60ea), `FROZEN_CRITERIA_A1.md` (68ce4d20cb), `QW4A1_STATEMENTS_FROZEN.txt`,
`QW4A1.lean`, `build_qw4a1.py`, `a1_numbers.py`, `a1_map.py`, `a1_assembly.py`, `twins/`, and the captured
outputs `a1_numbers.out/.json`, `a1_map.out/.json`, `a1_assembly.out`,
`QW4_A1_CENTRES_results.json`, `qw4a1_build.out`, `qw4a1_axioms.out`, `qw4a1_twins.out`, `qw4a1_anchors.out`.

Not read: any file of another lane of this wave (QW4_CHART_DENSITY, QW4_FORMATION, QW4_S12D_HELD, QW4_SYMCRIT_P,
QW4_WLAW_LOCAL, QW4_MOVING_ACTION, QW4_GRID_RATIONALS, QW4_HEALTH_CONST, QW4_HCK1_JUNCTION, QW4_S2B_WEAK,
QW4_S14B_DOMAIN, QW4_SLIP_LIFT, QW4_ELV1_CENTER, QW4_G0B_FLUX, QW4_S18_INTEGRATED); no raw data file; no network.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
