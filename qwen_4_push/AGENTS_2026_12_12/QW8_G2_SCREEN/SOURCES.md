# QW8_G2_SCREEN — SOURCES (every record file read, with its commit pin or working-tree state)

Lane QW8_G2_SCREEN, qwen_4_push wave 2026-12-12. Read-only. No network. Pins are the last commit that touched
each file on `main` as read during this lane (`git log -1 -- <path>`); where a lane's own origin hash is quoted
inside a later file, both are given.

## The question and the wave rules

| file | pin | what it supplied |
|---|---|---|
| `qwen_4_push/neon_suggestions/12_MISSING_SIX_PILLARS.md` | `f6b9c00084` | item 31 verbatim: the two invariants, the three depth numbers, the G2 band, G6 `L* >= 21.7 pc`, G1/G3/G8/SFR1, the inner-GC falsifier |
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | `393f0a9049` | house rules: the word scale, fitted constants, footings never pooled, commit discipline, deliverable set, termination line |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5.md` | `6dfecff195` | the `qwen_4_push wave 2026-12-12` termination line and the wave-5 standing rules |

## The record state the lane grades against

| file | pin | what it supplied |
|---|---|---|
| `closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md` | `e2ea58155d` (quotes its own origin `93242c00e9`) | the G1, G2, G3, G6, G8, G12 rows: words, deciding numbers, origins; the 10/5/2 tally; section 3's three G2 facts |
| `closure_2026_12_08/FRZ1_record_freeze/FREEZE.md` | `5d43415f65` (origin `8e4671fe4e`, addendum `a4a71eb1e1`) | the G2 band rows, `L* = 25 pc` FITTED, the gravity constants |
| `closure_2026_12_08/FRZ1_record_freeze/FRZ1.lean` | `e2ea58155d`-era | the certified tally (quoted, not re-run here) |
| `closure_2026_12_08/ALT1_screen_alternation_g2_g6/RESULT.md`, `ALT1_CRITERIA.md` | `c019505b22` (own origin `f2e17f6df2`) | the one-variable no-go; its last line names this lane's door (two-variable screens not excluded) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_G8_SHAPE/REPORT.md`, `FROZEN_CRITERIA.md` | `1f9dcb7b8f` (criteria `0b98fedf65`) | the single-length `O2` no-go (`P1 ∧ P2b = 0` over 672 members); the in-band witness W1 (`din` c=2: S4 1.1625/1.2194, chi2 7.398/8.610); the P2b floor clause; the P4 `min F^` reading of SFR1 |
| `cq_lanes_2026_11_04/CQ2_v3s_dr4_seal/README.md` | `95303af61c`-era (read from the working tree) | form B Newtonian at binaries (`gamma_v - 1 = 8.1e-6` at 20 kAU); the v3s screening derivation; the pipeline's Newton bias 1.0019/1.0100 |
| `closure_2026_12_08/SFR1_filter_relativistic_lift/RESULT.md`, `SFR1_CRITERIA.md` | `cdabf32986` (own origin `babb31f6f7`) | SFR1 D4: `omega^2 = rho~/(w F^2)`, unbounded where `F^ -> 0`; the external-field negative-charge band 4-12 ell |
| `closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md` | `c80879dc2c` | the G2/G6/G15 reading table; the Arm-A anchors 1.1614/1.1917; sigma_b 0.0629/0.0572; the D15 label map |
| `doors_push_2026_10_22/D10_native_Lstar/README.md`, `d10_native_lstar_results.json` | `3ac0573063` | the G6 floor `L95 = 21.68 / 22.85 pc` at P1 E_mid; the band cells; the cluster table (sigma_obs, r_h,l, R_GC, L_V for NGC 2419, Pal 3, Pal 4, Pal 14); the sigma_p columns at Upsilon_V 1.67 (AQUAL/Newton); the MW `M_b 6e10`, Hernquist `a = 3 kpc` input |
| `closure_2026_12_07/PAL1_outer_halo_globulars/PAL1_CRITERIA.md` | `4e2a5248bd` | the outer-halo GC cells and the external-field convention `x_e = g_MW(R_GC)/a0` |
| `closure_2026_12_08/P4R1_pal4_robustness/RESULT.md` | `a1aa6fc348` (own origin `95a814004c`) | Pal 4's robustness cells and its NEWTON-PREFERRED corner (quoted, not re-run) |
| `closure_2026_12_05/CQ2R1_cq2_recommendation/` | working tree | the CQ2 recommendation context |
| `closure_2026_12_07/CQ2X1_cassini_efe_quadrupole/` | working tree | the Cassini/EFE quadrupole context |

## The machinery this lane reuses read-only

| file | pin | what it supplied |
|---|---|---|
| `closure_2026_12_09/MUT1_lagrangian_mutation_search/mut1_core.py` | `b36f99d5a4` | the record's own graders: `S_member`, `pair_S`, `g2_grade` (BinsHarness + ArmHarness pooled S4/EXT), `pal4`, `r99`, `sun_grade`, `bkey_kinetic_ok` content, `GE`, `A0`, `BAND`, `L95`, `LMAX`, `label_down`, `CW` |
| `closure_2026_12_09/ASG1_action_grammar_search/asg1.py` | `b36f99d5a4`-era | the constants slice `mut1_core` execs (`G`, `MSUN`, `AU`, `PC`, `KPC`, `A0`, `T_HOST`, `LMAX_PC`, `GE`, `CW`, `label_down`) |
| `deepseek_push/AGENTS_2026_12_09_WAVE9/MASTER_SCREEN/ms_harness.py` | `b36f99d5a4`-era | `BinsHarness`, `ArmHarness` (TWR1's registered pipeline: four 30,000-pair PQ populations, common random numbers, `rng([20261208, 0|1, k, tag])`) |
| `closure_2026_12_08/TWR1_tidal_window_reopened/twr1.py` | `dd4e60f4cb` (own origin `ba60603452`) | the pipeline source `ArmHarness` execs (`vt_custom`, `fit`, `SAVED`, `EXT`) |
| `closure_2026_12_08/SFA1_symmetric_filter_action/` | origin `447d7c8bc8` | SFA1's Gaussian filter row, cited for the SFR1 line (not recomputed) |
| `cw_lanes_2026_11_04/CW1_wide_binary_seal_dr4/` | own origin `b3be0ab954` | CW1's DR4 wide-binary population and its pin (asserted inside `mut1_core`) |

## This lane's own artefacts (produced, not read)

`FROZEN_CRITERIA.md` (committed alone first), `qw8_common.py`, `qw8_stageA.py`, `qw8_scan.py`, `qw8_ledger.py`,
`qw8_corner.py`, `qw8_twins.py`, `qw8_controls.py`, `qw8_falsifier.py`, and their `.out` / `.json` captures.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
