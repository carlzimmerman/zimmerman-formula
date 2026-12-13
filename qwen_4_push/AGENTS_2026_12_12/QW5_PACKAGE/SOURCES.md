# QW5_PACKAGE · SOURCES

Every file this lane read, with the commit pin of its last change on `main`, and what was taken
from it. Read-only throughout; nothing outside this folder was written. Pins are `git log -1 -- <path>`
at the time of the run; a later sibling edit does not invalidate the pin, it dates the read.

## 1 · The wave's own documents

| file | pin | what was taken |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | `393f0a9049` | house style, lane words, commit discipline, the termination line, the doors-closed list |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5_STATUS.md` | `dfc135a239` | the forty committed wave-5 lanes and their key numbers; the running-lane list; the open list |

## 2 · The gate matrix and its rules

| file | pin | what was taken |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_12/QW5_GATE_PATHS/FROZEN_CRITERIA.md` | `7ef0a3ef9b` | the 26-leaf-row inventory, the framework/data/regression classes, the path fields, the lexicographic ranking rule, the ruled-out doors, the twin rules |
| `qwen_4_push/AGENTS_2026_12_12/QW5_GATE_PATHS/REPORT.md` | `068e007289` | the 17-row matrix in the record's words, the ranked paths P1-P9, the three incompatibility pairs, the nine-path ranking |
| `qwen_4_push/AGENTS_2026_12_12/QW5_GATE_PATHS/gate_paths.json` | `9364cf72fe` | the record's seventeen words and requirements, read row by row and cross-checked against this lane's frozen copy (`package_build.py` asserts all 34 words) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_GATE_PATHS/gate_paths_build.py` | `800891f37d` | the 17-top-row list and the parent-carried-sub-row convention |
| `qwen_4_push/AGENTS_2026_12_12/QW5_GATE_PATHS/gate_paths_check.py` | `800891f37d` | the checker pattern (exit 0 on the deliverable and controls, non-zero on every twin) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_GATE_PATHS/twins/` (T1-T7, controls C1-C4) | `800891f37d` | the twin/control pattern copied in shape, not in content |

## 3 · The lanes whose numbers the item table carries

| file | pin | what was taken |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_12/QW5_ACTION_TERM/REPORT.md` | `a889e7715b` | the channel table (five exact zeros, CH3a the only carrier), the lemma `dQ_encl/dtau = 4 pi x_s^2 N (Xdot_s - V)`, `S_Sigma = int dtau int dx 4 pi x^2 J_s d_x theta`, `P_EX`/`P_DON`, the seven-pass cost (six zeros + `Delta p = 0.039805 / 0.041560`), `Q_req = 3.558300 / 4.489800 M_b`, the released energy `9.1373e51 / 1.2727e52 J`, `A5 = 0.603236 / 0.546476` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_DONOR/REPORT.md` | `3690afacd7` | `F = 0.5617840865190561`, `A = 0.4382159134809439`, `S = 0.2483780872238889`, the three ceilings `0.7800433013 / 1.6115852635 / 3.0261200623`, `d_tab = 0.2384801068143911`, `d_req = 0.5957795496 / 0.3172873259`, the table demand at `m = 0.90` `0.214632096` = 49.0% of `A`, the missing measured depletion |
| `qwen_4_push/AGENTS_2026_12_12/QW5_G11A_WITNESS/REPORT.md` | `dcc4d55139` | K1 (`m_min 0.836789 / 0.787286` vs `0.78004`, 1.0728x / 1.0093x; at `m = 0.90` 1.1538x), the six CENTRAL controls `70.5911 / 68.4094 / 72.3518 / 71.8533 / 72.9159 / 68.4512`, K2 (`Q_req` positive at R3, negative at the fold), K3 (donor stock 0), `D_3 = 0.08570 / 0.07770` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_TWO_LENGTH/REPORT.md` | `6fd13ac270` | the two-scale requirement `640.8457 / 675.4300`, the binary `6.978 kAU = 0.033830299 pc`, the floors `21.68 / 22.85 pc`, `r_e = 6.84313 / 7.07401 kAU`, the graded `r_e` S4 `1.1969-1.2694 / 1.2606-1.3362` (12/12 break G8), the single-power-law lemma, MUT1's `0.05832 pc` fit, ASG1's 65,610 steps, the class C_M gap `0.0144` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_G2_PATH/REPORT.md` | `617d9d6c70` | the band `1.1614-1.1814 / 1.1917-1.2267`, `gamma_v - 1 = 8.1e-6` (19,926x / 23,667x), the class C_M proof, the 0/5 dynamics witnesses, G2-R retirement, the D15 label `2.19 / 2.75 sigma` from Newton and `0.38 / 0.60 sigma` from the anchor, the 3 sigma_b thresholds `0.1887 / 0.1716`, the tally arithmetic table 10/4/2/1 -> 11/3/1/1 + 1 RETIRED |
| `qwen_4_push/AGENTS_2026_12_12/QW5_Q2NEG/REPORT.md` | `2b36579c6f` | the F2K34 witness `q2 = -0.02`, `Q_u(0+) = -0.040`, the join at `0.20 x_ta`, Z0-Z8 PASS 6/6, the positivity boundary `q2*_Z2 = -5.37e-2 .. -6.09e-2` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_LENS_Q2/REPORT.md` | `254b868860` | `f_DM(<R_E) = 1.32% / 1.39%` Chabrier and `0.74% / 0.78%` Salpeter against `60.5% / 31.0%`, the shortfalls 45.9x / 43.5x (and 42.0x / 39.7x), the lift `+0.2218` points and `0.373%` of the gap, the `q2 = -0.05` non-monotonicity |
| `qwen_4_push/AGENTS_2026_12_12/QW5_MEMBER_VS_LENS/REPORT.md` | `fdebbb9ebe` | the `q2 = 0` member `f_DM(<R_E) = 1.10% / 1.14%` against `60.5%` (55.0x / 53.1x), the X-COP `R_member` gap 2.00x / 2.06x, the estimator definition |
| `qwen_4_push/AGENTS_2026_12_12/QW5_INNER_MATCH/REPORT.md` | `183b5fcafa` | the full member `0 -> 3.5 x_ta`, `q2 = 0` exactly, `c3 = +0.0140..+0.0187`, `rho(0+) = +3.34e-3..+4.45e-3`, the six W1 CENTRAL controls, `max|DeltaSigma ratio - 1| <= 5.7e-10` above `u_m` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_STATIONARY/REPORT.md` | `29de2a82b8` | the member is a genuine stationary configuration of `F[C,Q]` (S0-S10, `|dF|/A <= 7.18e-12`), the boundary terms |
| `qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_NONHELD/REPORT.md` | `9db154b619` | the origin-regular family EMPTY, `q2 = 1` has no `C^2` solution, `c4 = -eta^2 q2/(4(1-q2)) < 0` for `0 < q2 < 1` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_DYN/REPORT.md` | `9a2f96ec72` | the held family bound `64/125 <= C(x_ta)/C(0.8x_ta) <= 1`, `u_max = 0.0221 x_ta`, `mu <= 1.2511/Mpc` (158x below MKV1) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_J_DERIVE/REPORT.md` | `07271facb6` | J is equivalent to the matching operator's injectivity; the missing Kreiss symmetriser; F1 rank `2 <= 2 < 4`, F2 rank `4 < 5`, F3 `|Delta| = 0`; the thinnest certified margin `2.189e-05`; the kinetic diagonal `(-1, 0, 0, -1/8)` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_R5_SLIP/REPORT.md` | `5ca2c7be3b` | the slip sector can only REMOVE lensing mass; max total ratio `0.1834`; `Erad = 1 - Q^2 - Lam R^2 + ...` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_HEALTH_SCREEN/REPORT.md` | `0c8ef60c8c` | the healthy domain `H = {0<alpha<2 and (eps>0 or eps<-2/3)}` and the record's point `(0,0)` on the degenerate line (context for the G8 row) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_NORM/REPORT.md` | `2bda0187b7` | A5 `5.41/(C_law/M_b) = 0.603236 / 0.546476`, shortfall 1.6577x / 1.8299x; the formation normalisation is transport |
| `qwen_4_push/AGENTS_2026_12_12/QW5_G0B_POST/REPORT.md` | `457d703426` | the charitable reading `1 - X/(C_law/M_b) = 0.39676 / 0.45352` (P5); every continuation arm UNCHANGED |

## 4 · The record files the rows and items cite

| file | pin | what was taken |
|---|---|---|
| `closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md` | `e2ea58155d` | the seventeen rows and their words (10 / 5 / 2), the parent-sheet convention, the per-row deciding numbers |
| `closure_2026_12_08/FRZ1_record_freeze/FREEZE.md` | `5d43415f65` | the G2 band anchors 1.1614 / 1.1814 / 1.1917 / 1.2267 |
| `closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md` | `c80879dc2c` | G2-R retirement, the D15 label table, the 3 sigma_b rule |
| `astra_63_push/README.md` | `736004a2ef` | the adopted tally 10 / 4 / 2 / 1; the literal 10 / 5 / 2 |
| `astra_63_push/WAVE4_CLOSE.md` | `a1c1173e52` | the adopted-tally decision, the stop rule |
| `astra_63_push/CLOSURE.md` | `6d19b7f2a9` | the G0b / G13a / G2-G15 closure rules, "a change to rules 5 or 6 defines a new candidate" |
| `astra_63_push/LENSING.md` | `f700a12b4a` | the G11a table, the fixed-shape LP lower bound `m >= 0.836789 / 0.787286` at the `73.68263852` line, the universal reading's failure at `F = 0.56178`, `A = 0.43822`, `0.78004` |

## 5 · What was not read, and why it does not enter a number

- No network; no fetch; no dataset download. Every datum named in the dossier (D15, D16, the donor
  depletion) is reported as *not on disk* — the lanes say so and this lane repeats it.
- The Lean certificates of the source lanes are cited by their lanes' reports, not re-audited here;
  no Lean statement enters this dossier.
- No sibling lane's `_scratch/` was read or used.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
