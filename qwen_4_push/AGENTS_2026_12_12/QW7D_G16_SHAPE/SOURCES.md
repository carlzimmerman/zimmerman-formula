# QW7D_G16_SHAPE · SOURCES

Every record file read for this lane, with the commit that last touched it (read-only throughout; nothing in the
record was edited). Files are cited by repo-relative path. The lane's own files are listed in `REPORT.md` §10.

## Wave / house rules

| file | pin | used for |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | `393f0a9049` | house style, footing values, deliverable set, commit discipline, Lean rules (not a Lean lane) |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5.md` | `6dfecff195` | the wave's termination line and lane conventions |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5_STATUS.md` | (working tree, board) | the board's G16_AXI2D entry and the running-lane list |
| `qwen_4_push/AGENTS_2026_12_12/HANDOFF_2026_12_13.md` | (working tree) | G16 AXI2D one-line summary and the overnight state |
| `qwen_4_push/AGENTS_2026_12_12/FINAL_CLOSURE_2026_12_12.md` | (working tree) | the reachable-maximum tally, for scope only |

## The row and the question

| file | pin | used for |
|---|---|---|
| `closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md` | `e2ea58155d` | the G16 row: NOT DECIDED by 12-07n; exact-field reading FAILS printed beside; "2.0 / 3.9 errors from the local K_z row"; the tally |
| `closure_2026_12_07/OWNER_DECISION_2026-12-07n_G16_NOT_DECIDED_FOR_FORM_B.md` (decision `a65f045012`) | `a56187a250` | the G16 word and its printed-beside sentences: "NOT DECIDED is not PASSES and no equation of the record produces a round reading" |
| `closure_2026_12_07/PSR1_pulsar_line_of_sight_accelerations/G16_ROW_2026-12-07n.md` | `f582faa979` | "no route to PASSES without an equation fixing the cold component's shape around a disc"; the three-reading bracket |
| `closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md` | `c80879dc2c` | §7: D16's two data routes; the G16-H / G16-P options; G16-P = "an equation of the record fixes the round shape and that one shape is graded blind on D16" |
| `closure_2026_12_08/PRX1_open_row_preregistration/PRX1_ADDENDUM_A1_FRD1_AND_G16_RULE.md` | `9191ed2833` | Carl's kill rule of 2026-12-09 ("Only if one survives"); the G16-H/G16-P question restated as open |
| `closure_2026_12_08/CARLS_DECISION_2026-12-09_G16_KILL_NEEDS_A_SURVIVOR.md` | `18a43b17c4` | the survivor rule; DPS1's NOT DECIDED |
| `closure_2026_12_07/RKZ2_vertical_bracket_halo_free_rows/RKZ2_CRITERIA.md` | `4b7deb60d9` | RM-v's literal construction (`M_c(<r) = r^2 g_law(g_Np(r))/G - M_b(<r)`), the bracket and the brute bands |
| `closure_2026_12_07/RKZ2_vertical_bracket_halo_free_rows/RESULT.md` | `b73e6f3de7` | RM-v's K_z bands and the "census dependence" finding (both used as comparators only) |
| `closure_2026_12_07/RKZ3_vertical_bracket_settled_census/RKZ3_CRITERIA.md`, `RESULT.md` | `12813284cd` | RM-v/RM-phi bands, the nine census variants, C4's 3 % construction tolerance |

## The carrier sector

| file | pin | used for |
|---|---|---|
| `astra_63_push/THEORY.md` | `fbb4b0d5be` | `F[C,Q]`, `(N1)-(N5)`, `W(p)`, the held closed form `C = T^2/(T+x^2)-1`, "minimise over C at fixed Q", the `Q`-as-data reading |
| `qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_STATIONARY/REPORT.md` | `29de2a82b8` | the record's own scope statement that the `Q` slot is "a data input the record does not supply"; strict convexity of `F[C,Q]` at fixed `Q` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_STATIONARY/FROZEN_CRITERIA.md` | `230edb8584` | the frozen Dirichlet class and the six-cell control |
| `qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_DYN/REPORT.md` | `9a2f96ec72` | the held branch and the `C = -1` endpoint (context only) |
| `closure_2026_12_11/SRA1_static_reduction_from_action/VERDICT.md` | `1897c6f44e` | the exact static density of action (A) in spherical isotropic gauge, `P` eliminated at the Legendre value (the `P` sector has no free function there) |
| `closure_2026_12_10/DRV1_derivation_spine/FROZEN_CRITERIA_A22.md` | `3cc8abefc3` | the ADM-split context of the static derivation (read for the dispatch's "ADM reduction" pointer; not used numerically) |

## Data and field machinery (read-only imports)

| file | pin | used for |
|---|---|---|
| `closure_2026_12_07/PSR1_pulsar_line_of_sight_accelerations/psr1_field.py` | `ee61cf9023` | `Grid` (fineness 1.5/2.0), `census_density("mcm")` (McMillan 2017), `solve` (Newton and AQUAL `mu = x/(1+x)`), `law_g`, `face_gmag`, `phi_sph_aqual` |
| `closure_2026_12_07/PSR1_pulsar_line_of_sight_accelerations/psr1_fields/` | `61b3371eaf` | the record's stored exact-field tables (read for the C3 comparators; not re-used as input) |
| `closure_2026_11_11/DW1_desi_dr2_mw_mass/dw1_results.json` | `21748e1d74` | the 13 DESI DR2 III `M_all` points, their errors, `M(<80) = 6.36 +- 0.50 e11`, `A* = 1.325 +- 0.035 / 1.145 +- 0.033`, `chi2/dof 0.258 / 0.217`, the absolute A = 1 prediction `5.691e11 / 6.218e11` |
| `closure_2026_11_28/LFL1_like_for_like_milky_way/RESULT.md` | `8085f60556` | the form-B `V_c` bands at R0/20/30/40/50/60 kpc, both footings |
| `real_research/data/mw_kz11_bovyrix2013_table3.tsv` | `f33d4e86a9` | the 43 Bovy & Rix 2013 Table 3 rows (K_z at 1.1 kpc, E1 errors, E2 = 5 % added in quadrature) |
| `closure_2026_12_02/KZD1_vertical_force_self_built/RESULT.md` | `7ff0de6305` | context for the K_z measurement's systematics (read; not used in any number here) |

## The G16 lane whose row this lane grades

| file | pin | used for |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_12/QW6_G16_AXI2D/FROZEN_CRITERIA.md` | `c942a20497` | the frozen `q_rho` definition, the gates G1–G5 and the K_z/V_c/A* thresholds, the M1/M2 models |
| `qwen_4_push/AGENTS_2026_12_12/QW6_G16_AXI2D/REPORT.md` | `49108971f7` | the numbers this lane re-derives (0.6682/0.6640; 68.68/69.63; 196.5/199.1; 1.1904/1.0974; exact field 0.0762/0.0741 and 92.39/96.98; chi2 215.5/303.9) |
| `qwen_4_push/AGENTS_2026_12_12/QW6_G16_AXI2D/DEPARTURES.md` | `49108971f7` | D1's lift-is-modelling statement, D3's sample-cell offset, D15's flatten-to-1D warning (the twin trap reused in T3) |
| `qwen_4_push/AGENTS_2026_12_12/QW6_G16_AXI2D/scripts/axi2d_common.py` | `52cb7d0293` | the `Field`/`qrho`/`kz_grade`/`desi_grade` conventions this lane re-implements (read, not imported) |

## Read, not used

| file | pin | why |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_12/QW6_G3_PHANTOM_BRAID/HEALTH_ADDENDUM.md` | `3c67597f53` | it is the "KYY / ADM reduction" the dispatch points at, but it is the KGB scalar quadratic action for the phantom-braid health rows (`A`, `B`, `c_s^2`), not the carrier's axisymmetric shape (DEPARTURES D13) |
| `closure_2026_12_08/FRZ1_record_freeze/` other rows | `e2ea58155d` | the tally and the adjacent rows, for scope only |

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
