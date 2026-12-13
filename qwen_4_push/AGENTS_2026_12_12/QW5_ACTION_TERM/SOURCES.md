# QW5_ACTION_TERM — sources

Every record file this lane read, with its commit pin (`git log -1 --format=%h -- <path>`), and
what it was used for. Read-only: this lane edited none of them. All pins as of `a578d4241c` (this
lane's FROZEN_CRITERIA commit) and re-checked before the result commit.

## The shared brief and the wave board

| file | pin | used for |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | `393f0a9049` | house style, lane words, commit discipline, the termination line |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5_STATUS.md` | `9bc6ee4169` | the 37 committed lanes and their numbers; the open list; the seven at-risk passes' context |

## The action and its chain

| file | pin | used for |
|---|---|---|
| `astra_63_push/THEORY.md` | `fbb4b0d5be` | the action verbatim, `F[C,Q]`, `W`, the shell law, the energy, the variables (`x, eta, tau, Q, V, p`), the clock as a field (`v = d_r theta`) |
| `astra_63_push/CLOSURE.md` | `6d19b7f2a9` | section 1 step 3: the surface law `dQ/dt = 4 pi R^2 (N dR/dt - J_r) + S`, the donor debit, the phantom counted once, the energy balance |
| `astra_63_push/README.md` | `736004a2ef` | item 1: "a new source or rule is a new candidate"; the G11a/G0b order of work |
| `astra_63_push/CHAIN.md` | `d8af70267a` | step 3: `N = rho + (r^2 P_r)_r/r^2`, `N_t + (r^2 N v)_r/r^2 = 0`; step 5: formation and nonvacuity |
| `astra_63_push/polarization/RESULT.md` | `1046e82969` | "no independent free multiplier from the polarizations" (the multiplier slot's record reading) |

## The gate-path row and the witness that sets the numbers

| file | pin | used for |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_12/QW5_GATE_PATHS/REPORT.md` | `068e007289` | row P4 P_ACTION_TERM (2 postulates, seven passes at risk); the seven gates' measured values and margins (G0a, G1, G3, G4, G5, G8, G9); JCL1 section 9 as the specification; OCS1 as the no-go |
| `.../QW5_G11A_WITNESS/REPORT.md` | `dcc4d55139` | K2 (`Q_req` at `R_3`), K3 (debit, donor stock), C4/C5/C6 (fold, one-sided bound, closed cycle), `R_3 = 86.53 kpc`, `M_b` |
| `.../QW5_G11A_WITNESS/QW5_G11A_WITNESS_results.json` | `dcc4d55139` | `M_b`, `a0`, pairs K2/K3, witnesses C5/C6 |
| `.../QW5_G11A_WITNESS/QW5GW_FLUX.json` | `dcc4d55139` | section C6: `Rf_min/Rf_max`, `dQ_half`, `closed_loop_rel`, `D_fold`, `D_bar`, device delivery |
| `.../QW5_G11A_WITNESS/QW5GW_MEMBER.json` | `dcc4d55139` | C3: debit, ledger residual, `counted_once`, `C_don`, `R3_device`, `R3_settle` |

## The formation, the fold, and the ledger

| file | pin | used for |
|---|---|---|
| `.../QW5_G0B_POST/FROZEN_CRITERIA.md` | `394e65db34` | `D_3 = Q/C_law(R_3(t))`, target `D_3 >= 1` (P4), charitable target `1 - 5.41/(C_law/M_b)` (P5) |
| `.../QW5_G0B_POST/REPORT.md` | `457d703426` | the target FAIL at 11.5-12.8x; the charitable 4.6-5.8x; every arm moves `D_3` by <= 1.168% |
| `.../QW5_G0B_POST/QW5_G0B_POST_results.json` | `1e7deab602` | `X = 5.41`, `supply_over_Mb = 59.5`, `d3_frozen`, `bench.B.*` (`C_over_Mb`, `required_once`) |
| `.../QW5_FORMATION_NORM/QW5_FORMATION_NORM_results.json` | `2bda0187b7` | A5 (`5.41/(C_law/M_b) = 0.603236/0.546476`), `r_M` benchmark chain, delivered `M_b` at `R_3` (0.76858/0.76921) |
| `.../QW5_FORMATION_NORM/REPORT.md` | `2bda0187b7` | "transport selects no amount"; the delivered charge equals the brought charge exactly |
| `.../QW5_FORMATION_CONT/REPORT.md` | `f63dc6b0f7` | multi-stream continuation, folds, the stall; `G0b D_3 = 0.08570/0.07770` not moved |
| `.../QW5_FORMATION_CONT/FROZEN_CRITERIA.md` | `c6fb782dd6` | T2(ii) pressure channel `c_s2_crit` (quoted only as not-this-lane's) |
| `.../QW5_CAUSTIC_TRANSPORT/REPORT.md` | `18b1c63de5` | the distributional identity, the shell-sum ledger, the fold atom, the smooth-band failure (38.065x) |
| `.../QW5_CAUSTIC_TRANSPORT/FROZEN_CRITERIA.md` | `cc04fe2637` | P1-P10 as frozen |
| `.../QW5_FORMATION_TAU/REPORT.md` | `e930afd0f8` | the only committed `tau*`: edge family 210.1824 can / 242.2951 alt, word OPEN (used for the illustrative rate only) |

## The record's own objects this lane leans on

| file | pin | used for |
|---|---|---|
| `.../QW5_FORMATION_ENERGY/FROZEN_CRITERIA.md` | `d3ba282801` | A2/A4: the multiplier slot is `delta F/delta Q = W'(p)`, coefficients `+1`/`+1`, the doubled variant breaks the energy identity |
| `.../QW5_FORMATION_ENERGY/REPORT.md` | `90d3ec0b8a` | the A2/A4 residuals and the energy identity `dE/dtau = L2 Xdot_2 - L1 Xdot_1` |
| `.../QW5_CARRIER_STATIONARY/REPORT.md` | `29de2a82b8` | the record member's boundary terms: `|c3| = 0.0140..0.0187`, `|C_u(U)| = 98.7..108.4`; Dirichlet at both ends |
| `.../QW5_CARRIER_NONHELD/REPORT.md` | `9db154b619` | the carrier's `|p| <= 7.943e-2` at `0.8 x_ta` (the comparison printed beside `Delta p`) |
| `.../QW5_P_ELIM/REPORT.md` | `475a76640d` | D5: THEORY.md's `F[C,Q]` paragraph has a sign discrepancy vs its printed radial equation; the `Q - C = x^2 u^2 p` flux identity |
| `.../QW5_WALLOFF/FROZEN_CRITERIA.md` | `aee270c394` | C2: `h` is the record's reduced-action multiplier; the free-boundary stress is stated, not built |

## The doors and the specification the new term must answer to

| file | pin | used for |
|---|---|---|
| `closure_2026_11_28/JCL1_joint_closure_statement/JOINT_CLOSURE_STATEMENT.md` | `05e0721a71` | section 9's four conditions for reopening; H2 (charge creation CLOSED); H8 (no outlet in the action as written) |
| `closure_2026_12_10/OCS1_outside_charge_class/RESULT.md` | `ebf669416e` | the 13-clue class; "no frame is both outside the class and able to switch the law on"; the K-plant `lambda v s(x)`; C1 (the phantom's mean is 0) |
| `closure_2026_12_10/FDP1_field_depletion_cost/A1/RESULT.md` | `cc11a8aa1d` | cold can never gain charge inside a freely falling shell; the overlap 91.4/93.1% (P_DON's falsifier) |
| `qwen_4_push/AGENTS_2026_12_11/QW4_G0B_FLUX/REPORT.md` | `cadf1c7f78` | the transport identity verified; `D_3 = 0.08570/0.07770`; charitable 4.630x/5.837x; "the no-go is a transport-magnitude no-go"; the patch supply and the ledger |

## This lane's own files (pins written by the result commit)

| file | pin |
|---|---|
| `FROZEN_CRITERIA.md` | `a578d4241c` (alone, before any script or number) |
| `REPORT.md`, `DEPARTURES.md`, `SOURCES.md`, `scripts/`, `twins/`, captures, `QW5_ACTION_TERM_results.json` | the result commit on top of `a578d4241c` |

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts
nothing; changes no gate word.
