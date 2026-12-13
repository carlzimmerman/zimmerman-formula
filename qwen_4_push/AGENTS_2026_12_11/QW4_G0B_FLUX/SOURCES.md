# QW4_G0B_FLUX — sources read, with commit pins

Every record file this lane read, with the last commit that touched it on this snapshot
(`git log -1 --format=%h -- <path>`). The record files are read-only here. The working tree may
carry uncommitted sibling edits; the pins are the committed state. No network was used.

## Wave and lane

| file | pin |
|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | `1fbf00cdc6` |
| lane `FROZEN_CRITERIA.md` (this lane, committed alone first) | `15d0440683` |

## astra_63_push (the question)

| file | pin |
|---|---|
| `astra_63_push/CLOSURE.md` (section 1 step 3, G0b) | `6d19b7f2a9` |
| `astra_63_push/AUDIT.md` (G0b scoped no-go; erratum warning) | `24b957ae51` |
| `astra_63_push/THEORY.md` (moving clock, 99 % bound, local system) | `fbb4b0d5be` |

## closure_2026_12_10 (erratum, decisions, joins)

| file | pin |
|---|---|
| `closure_2026_12_10/CARLS_DECISION_2026-12-10_ZBS2_TILT_SIGN_ERRATUM.md` | `ebf669416e` |
| `closure_2026_12_10/CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md` | `481a170ed3` |
| `closure_2026_12_10/FPC1_first_principles_chain/RESULT_A6.md` (corrected composite, `J = -N grad xi`) | `5d550dda57` |
| `closure_2026_12_10/FDP1_field_depletion_cost/A1/RESULT.md` (transfer forbidden) | `cc11a8aa1d` |
| `closure_2026_12_10/FDP1_field_depletion_cost/A2/RESULT.md` (U-shape not held) | `35a2a6c817` |
| `closure_2026_12_10/DJN1_dynamic_join/RESULT.md` (dynamic join, charge balance) | `6bfbfef20a` |
| `closure_2026_12_10/ZBS2_phantom_charge_and_dust_profile/RESULT.md` (phantom is the charge) | `ebf669416e` |
| `closure_2026_12_10/ZBS1_g0b_swing/RESULT.md` (prior reading, withdrawn) | `b781eaad6a` |

## G0B lane records (doors closed; carried, not redone)

| file | pin |
|---|---|
| `deepseek_push/AGENTS_2026_12_10/G0B_DERIVE2/REPORT.md` (NO DERIVATION) | `2bb857b8b1` |
| `deepseek_push/AGENTS_2026_12_10/G0B_FIXED/REPORT.md` (NO SELECTION) | `c60f1b7e20` |
| `deepseek_push/AGENTS_2026_12_10/G0B_HORIZON/REPORT.md` (NO, both routes) | `adf00b6307` |
| `deepseek_push/AGENTS_2026_12_10/G0B_DERIVE/` | empty on this snapshot (DEPARTURES D1) |

## The integrated histories and the cell data

| file | pin |
|---|---|
| `closure_2026_11_14/CSD1_charge_delivery_at_the_caustic/RESULT.md` | `0feba357f5` |
| `closure_2026_11_14/CSD1_charge_delivery_at_the_caustic/csd1_shells.py` | `c7b3195af1` |
| `closure_2026_11_14/CSD1_charge_delivery_at_the_caustic/csd1_grade.py` | `af929db57f` |
| `closure_2026_11_14/CSD1_charge_delivery_at_the_caustic/runs/*.json` (24 runs read: six S-cos `_A11.3` at log M_b 9, 10.45, 11.5 both footings; 18 S-seed at 8, 9, 9.4, 10, 10.45, 10.7, 10.9, 11.2, 11.5 both footings) | `031674b8b5` (all 24) |
| `deepseek_push/AGENTS_2026_12_09/R6CONV/REPORT.md` | `fe264016b0` |
| `deepseek_push/AGENTS_2026_12_09/R6CONV/r6conv_budget.json` (per-cell `C_law`, `D_3`, `Phi_3/c^2`, `M_pass`) | `fe264016b0` |
| `fable52_push/FLD1_fold_reach/RESULT.md` (the fold, 1.6-5.1 %) | `a406b188aa` |
| `fable52_push/FLD1_fold_reach/fld1_shells.py` (the shell equation, read) | `0d9227c7d5` |
| `fable52_push/COL1_clock_collapse/RESULT.md` (charge conservation, 1-4 %) | `57cab5f017` |

## Rules and form

| file | pin |
|---|---|
| `closure_2026_11_29/FORM6_form_b_six_rules_adopted/FORM_B_SIX_RULES.md` (rules 1-6) | `61b5a0982e` |

## Lane artefacts (this folder, written by this lane)

| file | note |
|---|---|
| `FROZEN_CRITERIA.md` | committed alone first, `15d0440683` |
| `g0bf_identity.py`, `g0bf_identity.out`, `g0bf_identity.json`, `g0bf_identity_MUTATE.out`, `g0bf_identity_MUTATE.json` | K1-K3, C1-C2, MUTATE M1 |
| `g0bf_cosmo.py`, `g0bf_cosmo.out`, `g0bf_cosmo_MUTATE.out`, `g0bf_cosmo_MUTATE.json` | K4-K12, M1/M2 |
| `g0bf_verify.py`, `g0bf_verify.out`, `g0bf_verify.json`, `g0bf_verify_MUTATE.out`, `g0bf_verify_MUTATE.json` | V1-V4 |
| `make_numbers.py`, `make_numbers.out` | final JSON, hashes, verdict |
| `QW4_G0B_FLUX_results.json` | merged record |
| `REPORT.md`, `DEPARTURES.md`, `SOURCES.md` | text |

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
