# GSC1 sources: every number on the chart

Information only. Draws no new measurement. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay
ADOPTED. Adopts nothing.

`gsc1_chart.py` reads the registered row directly from the outcome map, reads the DOI from the note's record file, and
checks every other number against its pinned line (verbatim quote) in `gsc1_numbers.json`. It stops if any pin fails.
All source files were committed and unmodified in the working tree when the chart was built.

| row / item | value (canonical / alt) | file | line |
|---|---|---|---|
| Registered gamma-hat, total sigma_b | 1.1375 +- 0.0629 / 1.1575 +- 0.0572 | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` | 3 / 10 |
| Distance above Newton (g-1)/sigma (title "2.2 to 2.8 sigma") | +2.19 / +2.75 | same | 4 / 11 |
| Registered label | UNDECIDED / UNDECIDED | same | 6 / 13 |
| Pairs, d < 250 pc | 7,416 | `closure_2026_12_05/DR4TIA1_blind_triple_injection_audit/RESULT.md` | 4 |
| Shell 250-500 pc gamma-hat, sigma_tot | 1.0525 +- 0.0365 / 1.0450 +- 0.0405 | `closure_2026_12_03/DR4CS1_shell_250_500pc/RESULT.md` | 17 / 18 |
| Shell's own (conditioned-mock) Newton reference | 0.9793 / 0.9788 | same | 17 / 18 |
| Shell pairs | 13,111 | same | 3 |
| Newtonian mock skies, no companions (mean, sky sd) | 0.9930 (sd 0.0407) / 0.9923 (sd 0.0405) | `closure_2026_12_05/DR4TIA1_blind_triple_injection_audit/RESULT.md` | 20 |
| Companion populations P-LO / P-DR4 / P-C | 1.020 / 1.027 / 1.037 ; 1.022 / 1.027 / 1.039 | same | 33 / 31 / 32 |
| Registered reading above those populations | 1.6-2.4 total sigma | same | 44 |
| Velocity-free companion fit: word, held-out misses | NO WORD (THE DETECTOR MODEL DOES NOT FIT); 9 of 26 | `closure_2026_12_05/DR4TIA2_velocity_free_companion_fit_then_blind_gamma/RESULT.md` 10; `.../ERRATUM_2026-12-05.md` | 10 ; 15 |
| Registered-size boost on RV-quiet pairs (forecast) | 1.145 / 1.170 | `closure_2026_12_05/DR4RVV1_epoch_rv_stability_veto_prereg/RESULT.md` | 57 |
| DR4-rate companions on RV-quiet pairs (forecast) | 1.039 / 1.042 | same | 52 |
| Gate G2 band (Arm A, registered) | 1.1614-1.1814 / 1.1917-1.2267 | `closure_2026_12_03/ARA3_action_search_all_gates/FROZEN_CRITERIA.md` (cited by GTL1 LEDGER rows G2, lines 36-37, as ARA3:40) | 40 |
| Fingerprint 1: excess 0.3-2 kAU | +0.0377 +- 0.0063 (6.0 sigma); 2-30 kAU pool +0.0545 +- 0.0090 | `closure_2026_12_03/DR4SX1_rb_outside_2_30_kau/RESULT.md` | 16 |
| Fingerprint 1: acceleration templates at 0.3-2 kAU | +0.004 to +0.006 | same | 23 |
| Fingerprint 2: T1 data / companions / boost | +0.0547 +- 0.0243 / +0.048 / -0.012 to -0.002 | `closure_2026_12_05/DR4TS1_companion_fingerprint_splits/RESULT.md` | 31 |
| Fingerprint 2: T2 below 2 kAU data / companions | +0.0173 +- 0.0174 / +0.063 | same | 32 |
| Fingerprint 2: T4 data / companions / boost | +0.0870 +- 0.0101 / +0.084 / -0.004 to +0.002 | same | 35 |
| Fingerprint 2: T5 data / companions / boost | +0.4308 +- 0.0855 / +0.396 / -0.033 to +0.002 | same | 36 |
| Fingerprint 2 caveat ("a boost plus companions would read the same") | text | same | 18-19 |
| Fingerprint 3: near-minus-far edge D_E | 0.057 to 0.062 (+- 0.020) lower near | `closure_2026_12_05/DR4TS3_edge_with_measured_eccentricities/RESULT.md` | 104 |
| Fingerprint 3: companions / boost predictions | -0.041 to -0.050 / -0.007 to +0.016 | same | 105 / 106 |
| Fingerprint 3: edge E beyond the central companion model | 4.7 to 5.3 sigma | same | 97 |
| Public note DOI | 10.5281/zenodo.24878866 | `closure_2026_12_05/WBN1_dr4_wide_binary_day_three_note_DRAFT/WBN1_record.json` | key `doi` |
| Epoch-RV veto: pre-registered, not scored | text | `closure_2026_12_05/DR4RVV1_epoch_rv_stability_veto_prereg/RESULT.md` | 1-6 (no score file in the lane) |

## Choices and limits

- The shell's alt row has two total errors, 0.0405 (sigma_sys b) and 0.0374 (b'); the chart shows 0.0405, the larger.
  The shell's references come from mocks conditioned on its own cuts, so its Newton reference is 0.979, not 1.000
  (grey ticks on the chart).
- The companion band spans the means of the three populations that pass DR4TIA1's veto-count check (P-LO, P-DR4, P-C);
  P-HI and T2 reach the registered value but fail that check (RESULT.md lines 34-35) and are not drawn.
- The Newton-skies bar is the sky-to-sky sd (0.04), not an error on the mean (0.0072).
- No row was left out: every item asked for was found in a committed file.

## Simple version (`gsc1_chart_simple.py` -> `gsc1_gamma_summary_simple.png` / `.pdf`)

Same pinned numbers and the same pin check (49 pins with the two added for this version). Plain-language labels:

| label on the simple chart | record term | file | line |
|---|---|---|---|
| setting A (dark-energy density) | canonical footing, rho = rho_DE | `closure_2026_12_03/KFP1_kappa_half_formula_chain/FORMULAS.md` | 23 |
| setting B (critical density) | alt footing, rho = rho_crit | same | 23 |
| "+2.2 sigma" / "+2.8 sigma" | (g-1)/sigma +2.19 / +2.75, rounded | `outcome_map_dr4.out` | 4 / 11 |
| "its own Newton baseline 0.98" | 0.9793 / 0.9788, both rounded to 0.98 | `closure_2026_12_03/DR4CS1_shell_250_500pc/RESULT.md` | 17 / 18 |
| "Excess is also present below 2 kAU, where no boost is predicted" | EXCESS ALREADY PRESENT BELOW 2 kAU; templates +0.004 to +0.006 | `closure_2026_12_03/DR4SX1_rb_outside_2_30_kau/RESULT.md` | 15, 23 |
| "Undecided" | registered LABEL UNDECIDED, both footings | `outcome_map_dr4.out` | 6 / 13 |

The mock-sky "±" on the simple chart is the sky-to-sky sd, as on the full chart. The companion row is the range of the
three populations that pass DR4TIA1's veto-count check (open marker at the DR4-rate one). The band row (gate G2) is
dropped in the simple version. The caption line is wrapped onto two lines so the DOI is not cut off.
