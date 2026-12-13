# QW5_GATE_PATHS · REPORT

Lane QW5_GATE_PATHS, qwen_4_push wave 2026-12-12. Frozen criteria `FROZEN_CRITERIA.md`, commit
`7ef0a3ef9b`, committed alone before any script, number, JSON or output existed in this folder.
Branch main; pathspec commits only. Read-only on every other lane and record file.

**This lane changes no gate word and adopts nothing.** Every word in the matrix is copied from the
record file named in its row. The "gates moved" entries in section 5 are CONDITIONALS — what a
framework with that ingredient would have to deliver — never a word issued here. kappa = 1/2, the
share 5.41 and L* stay FITTED. Footings are never pooled: canonical `a0 = 9.3603e-11 m/s^2`, alt
`a0 = 1.1312e-10 m/s^2`, every numeric cell per footing.

## 1 · The verdict

**INCOMPATIBILITY**, scoped. Three pairs, each with its own numbers; no single path reaches the six
framework-movable rows. The maximum named coverage is **3 of the 6** (P9: G0b, G13a, G16) plus one
data row (G15); G10c and G11a are reached by no named ingredient.

| pair | side A (the demand) | side B (the supply/structure) | number |
|---|---|---|---|
| **G10c central mass vs the carrier's positive-cusp class** | SLACS median `f_DM(<R_E) = 60.5%` Chabrier (50.0-67.0) / `31.0%` Salpeter (10.0-41.0) | the full carrier member predicts `1.10% / 1.14%` Chabrier, `0.62% / 0.65%` Salpeter | **55.0x / 53.1x** short (Chabrier), **50.0x / 47.7x** (Salpeter); the strongest central redistribution (`f = 1`) reaches `41.89% / 42.27%`, still **1.444x / 1.431x** short |
| **G11a added mass vs the supply accounting** | the fixed-shape solution needs `m >= 0.836789` (can) / `0.787286` (alt) at the `73.683` chi^2 line | the supply ceiling `mF <= A` gives `m <= 0.78004` at z = 0.3 and `0.52262` at z = 0 | **1.0728x** over at z = 0.3; **1.5064x** over at z = 0 (canonical) |
| **G2 boost vs the G6 floor (two lengths)** | a wide-binary boost at 2-30 kAU needs a switch between 10 AU and 2 kAU | G6 needs `L* >= 21.7 pc = 4.48e6 AU`; the G2-passing filter is at `6.978 kAU` | **641x** below the G6 floor; ALT1: no one-switch one-variable screen passes both |

Scopes, printed with the pairs: pair 1 is scoped to the record's reduced static carrier equations and
the `q2 <= 0` positive-cusp class (QW5_CARRIER_NONHELD, QW5_INNER_MATCH, QW5_Q2NEG) and to the SLACS
estimator of QW5_MEMBER_VS_LENS. Pair 2 is scoped to FDP1's population accounting and the fixed
profile shape (LENSING.md section 3). Pair 3 is scoped to one-switch one-variable screens (ALT1) and
form-B-class screens (HHG1). A NEW ingredient outside those scopes is OPEN, not excluded by this
report; that is what "scoped" means here.

What is explicitly not claimed: that no framework can ever pass all gates; that the record's words
move; that any path is adopted; that a formation history, a moving solution or a global stationarity
proof exists.

## 2 · The tally, and what "all gates" means

### Table M2 · parents and the tally

| parent | carries | word can / alt | record file |
|---|---|---|---|
| G0 | G0b | NO-GO (PROVEN) / NO-GO (PROVEN) | `closure_2026_12_10/CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md` |
| G10 | G10c | FAILS / FAILS | `closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md` |
| G11 | G11a | FAILS / FAILS | `closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md` |
| G13 | G13a | FAILS / FAILS | `closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md` |

Tally (17 top rows): **10 PASSES / 4 FAILS / 2 NOT DECIDED / 1 NO-GO**, total 17.

The matrix has **26 leaf rows**. Three classes, frozen in `FROZEN_CRITERIA.md` section 3:

- **framework-movable (6)**: G0b, G2, G10c, G11a, G13a, G16 — a completion can change the word;
- **data-only (7)**: G10b, G10d, G11b, G13b, G13c, G13d, G15 — only a named dataset or an
  instrument repair moves them;
- **regression (13)**: the ten parent passes (G1, G3, G4, G5, G6, G7, G8, G9, G12, G14) plus the
  sub-row passes G0a, G10a, G11c. A path that threatens one of these has a conflict.

"All gates" therefore means 10 passes preserved + 6 framework rows delivered + 7 data rows decided.
This lane can rank the first two; it cannot manufacture the third.

## 3 · The full matrix

Gap convention: for a row with a numeric line, the gap cell prints `short by X` when the measured
value is outside the line and `margin X` when it is inside, in the row's own units, per footing.
`-` means the record states the row as a clause, not a numeric line; the measured column then carries
the record's number. The uniform arithmetic (`gap = line - measured`, `ratio = line/measured`,
`shortfall` and `margin` by direction) is in `gate_paths.json` and is recomputed by
`gate_paths_check.py`.

### Table M1 · the 26 leaf rows, in the record's words

| id | word can / alt | observable | frozen rule | measured (per footing) | gap, shortfall to the line | passing requirement | record file |
|---|---|---|---|---|---|---|---|
| G0a | PASSES / PASSES | one covariant, local action written and its static weak-field limit derived | action written; static limit derived, not assumed (ARA3 FROZEN_CRITERIA section 3, G0) | static-limit residual <= 7e-40 (v3s + Pi^6, JCL1) | - | an action whose static weak-field limit reproduces g^2/(a0+g) = g_N with residual <= 7e-40, and G0b's delivery | `closure_2026_11_28/JCL1_joint_closure_statement/JOINT_CLOSURE_STATEMENT.md` |
| G0b | NO-GO (PROVEN) / NO-GO (PROVEN) | rule-6's charge delivered by the action's own clock flow at moving R3 | G0b stays FAILS until a lane with criteria frozen first derives rule 6's charge from the action's own clock flow (PRX1 section 8); no data row | D_3 = 0.08570 (QW4_G0B_FLUX); phase-average D_bar = 0.025495 / 0.023443 (QW5_G0B_PHASE); whole-share A5 = 0.603236 / 0.546476 (QW5_FORMATION_NORM) | can short by 0.9143; alt short by 0.9223 | D_3 >= 1 on both footings: delivered charge >= 5.41 x M_b inside R3, with a matched donor debit and energy balance; equivalently A5 = 5.41/(C_law/M_b) >= 1 | `closure_2026_12_10/CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md` |
| G1 | PASSES / PASSES | Cassini quadrupole \|Q2\| at g_ext = 1.778e-10 m/s^2 | \|Q2\| <= 5.2e-27 s^-2 on both footings, with an independent second calculation | max Q2 1.9e-34 s^-2 at L* 24 pc; second route 1.60865e-34 vs 1.60875e-34 (can), 1.36859e-34 vs 1.36898e-34 (alt) | can margin 5.2000e-27; alt margin 5.2000e-27 | \|Q2\| <= 5.2e-27 s^-2 | `rebuild_2026_10_22/AX1_action_for_law/v3s/README.md` |
| G2 | FAILS / FAILS | wide-binary gamma_v through the frozen estimator, 2-30 kAU, in Arm A's band | gamma_v in [1.1614, 1.1814] canonical, [1.1917, 1.2267] alt (PRX1 section 3) | gamma_v - 1 = 8.1e-6 at 20 kAU (Newtonian on both footings) | can short by 0.161392; alt short by 0.191692 | gamma_v - 1 in [0.1614, 0.1814] canonical; [0.1917, 0.2267] alt | `cq_lanes_2026_11_04/CQ2_v3s_dr4_seal/SEALED_PREDICTION.md` |
| G3 | PASSES / PASSES | PPN gamma, beta; planetary anomalous acceleration | gamma - 1 <= 9.8e-14 to 10 AU (can) / 1.3e-13 (alt); beta - 1 <= 1.1e-12; Mars 0.173 of its bound | Mars 0.173 of its bound; gamma - 1 at the printed bound 9.8e-14 / 1.3e-13 | can margin 0.827; alt margin 0.827 | gamma - 1 <= 9.8e-14 (can) / 1.3e-13 (alt); beta - 1 <= 1.1e-12; planetary anomalous acceleration within its bound | `rebuild_2026_10_22/V3W_v3s_weak_spots/README.md` |
| G4 | PASSES / PASSES | tensor speed c_T | c_T = c within the GW170817 window, derived | \|dv/c\| <= 5.1e-32 (can) / 6.2e-32 (alt) | - | c_T = c derived (\|c_T/c - 1\| inside the GW170817 window) | `rebuild_2026_10_22/V3W_v3s_weak_spots/README.md` |
| G5 | PASSES / PASSES | lensing slip Psi_1 - Phi_1; M_lens/M_dyn | light and matter see one potential, derived; slip <= 5.9e-15; M_lens/M_dyn = 1 to 6.5e-5 | slip <= 5.9e-15; M_lens/M_dyn = 1 to 6.5e-5 | - | Psi_1 = Phi_1 at O(GM), derived, with no fitted slip | `rebuild_2026_10_22/V3W_v3s_weak_spots/README.md` |
| G6 | PASSES / PASSES | outer globular clusters; the L* floor | L* >= 21.7 pc (can) / 22.9 pc (alt); the L* = 25 pc column not rejected (p >= 0.0027) | L* = 25 pc (FITTED) | can margin 3.3; alt margin 2.1 | L* >= 21.7 pc can / 22.9 pc alt, and the L* = 25 pc column not rejected | `doors_push_2026_10_22/D10_native_Lstar/README.md` |
| G7 | PASSES / PASSES | no dark-matter particle | no particle species (form B's second component is cold dark energy, a field component) | cold dark energy is a gravitating field component | - | no particle species, or (for a particle candidate) a checked non-detection under decision 12-08b | `closure_2026_11_09/OWNER_DECISION_2026-11-09_FINAL_FORM_B.md` |
| G8 | PASSES / PASSES | health H1-H3 | G8a, G8b (limits L1-L5), G8c by criterion B; the light-cone criterion A FAILS printed beside | G8a/b/c pass by criterion B; criterion A fails beside; any dynamical scalar must sit in H = {0<alpha<2 and (eps>0 or eps<-2/3)}, and the record's point (0,0) is on the degenerate line (QW5_HEALTH_SCREEN) | - | G8a, G8b within limits L1-L5, G8c by criterion B, with the criterion-A failure printed beside | `closure_2026_12_04/H2N3_h2_step2_independent_review/REVIEW.md` |
| G9 | PASSES / PASSES | preferred-frame PPN alpha1, alpha2 | alpha1 = alpha2 = 0 at beta = 0, within the published bounds | leaf tilt 1.7e-7 of the bound | can margin 1; alt margin 1 | alpha1 = alpha2 = 0 derived at beta = 0, within the published bounds | `rebuild_2026_10_22/AX1_action_for_law/v3s/README.md` |
| G10a | PASSES / PASSES | SPARC rotation-curve grader | rms <= 0.0660 dex | rms 0.0563 dex (can) / 0.0558 dex (alt) | can margin 0.0097; alt margin 0.0102 | rms <= 0.0660 dex | `closure_2026_11_06/CLOSURE_FINAL.md` |
| G10b | NOT DECIDED (RED TEAM) / PASSES | FG1 Upsilon tilt on the exact field | \|tilt\| <= 0.15 | +0.170 (bootstrap sd 0.127, printed permanently) / +0.090 | can short by 0.02; alt margin 0.06 | \|tilt\| <= 0.15 | `closure_2026_12_03/RTG10_red_team_g10_rows/RESULT.md` |
| G10c | FAILS / FAILS | LSB discs, AGC 114905, 105 HUDs: the upper 95% end of the median offset | upper 95% end >= -0.10 dex (line); G10c PASSES only if both the HUD median and AGC 114905 reach the line | HCR1 joint -0.422 (can) / -0.459 (alt); AGC 114905 -0.727 / -0.765; HUD median -0.647 / -0.686; FRIDA nine rows -0.074 (can) / -0.112 (alt) | can short by 0.322; alt short by 0.359 | HUD median and AGC 114905 upper 95% end >= -0.10 dex; and a central dark fraction inside R_E matching the SLACS median (60.5% Chabrier / 31.0% Salpeter) | `closure_2026_12_08/HCR1_hud_joint_corner/RESULT.md` |
| G10d | NOT DECIDED (RED TEAM) / NOT DECIDED (RED TEAM) | X-ray ellipticals, 7 systems, 2-8 R_e | \|offset\| <= 0.15 dex | +0.210 (Kroupa, can) / +0.189 (alt) | can short by 0.06; alt short by 0.039 | \|offset\| <= 0.15 dex on the standing stars-only rows | `closure_2026_12_03/RTG10_red_team_g10_rows/RESULT.md` |
| G11a | FAILS / FAILS | KiDS outer lensing, 0.5-1.1 Mpc, rule 6 at P9 | every radius group within 2 sigma and chi^2 p >= 0.01 at CENTRAL in every R3 variant | +0.142 dex at +6.2 sigma (can) / +0.139 dex at +6.0 sigma (alt) | can short by 4.2; alt short by 4 | every radius group within 2 sigma and chi^2 p >= 0.01 at CENTRAL, in every R3 variant | `closure_2026_12_03/FBR1_form_b_rows_at_p9/RESULT.md` |
| G11b | NOT DECIDED / NOT DECIDED | KiDS stacks, rows 12 and 13 | instrument must pass its own known answer, then the frozen re-grade | no power (KO3: instrument NOT REPAIRED, row 12 NO POWER); early types 4.9 s_tot above rule 6's layout | - | a repaired instrument and a frozen re-grade; the row then reads its own word | `closure_2026_12_07/KO3_kids_row12_instrument_repair/RESULT.md` |
| G11c | PASSES / PASSES | KiDS isolated lenses: lensing amplitude = dynamics | A consistent with 1 within its error | A = 1.129 +- 0.206 (can, +0.63 sigma) / 1.035 +- 0.187 (alt, +0.19 sigma); offset from 1 in units of its own error | can margin 1.37379; alt margin 1.81283 | A consistent with 1 within its error | `rebuild_2026_10_22/V3W_v3s_weak_spots/README.md` |
| G12 | PASSES / PASSES | Gaia DR4 Milky Way curve | no row reads EXCLUDED and LFL1 does not prefer the rival | LFL1 chi2 7.72 (can) / 7.01 (alt) against the best predicted halo 7.24 | can short by 0.48; alt margin 0.23 | no MWB1 row EXCLUDED and LFL1 not preferring the rival halo | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/RESULT_MILKY_WAY_2026-12-02.md` |
| G13a | FAILS / FAILS | outer cluster shear, G-OUT-M3, 1.42-3 Mpc, 109 clusters | \|Z\| <= 2 in both h cells (h 0.672 / 0.686), per footing | ZN4 +4.408 / +4.074 (can); +4.407 / +4.070 (alt); RTG13 red team +2.69 / +2.65 (easiest cell +2.18 / +2.15) | can short by 2.408; alt short by 2.407 | \|Z\| <= 2 in both h cells on both footings | `rebuild_2026_10_22/ZN4_cluster_resolution/README.md` |
| G13b | NOT DECIDED / NOT DECIDED | X-COP amount and radial shape | retained fraction at the last radius in [0.85, 1] and the shape rows inside their lines | retained fraction 1.095 [0.885, 1.259] at the ceiling; rows 14 and 16 PASSES TRIVIALLY, row 15 DEPENDS ON AN UNTESTED ASSUMPTION | can short by 0.095; alt short by 0.095 | a mass that does not assume hydrostatic equilibrium, good to better than 10 per cent, at R500 and beyond | `closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md` |
| G13c | NOT DECIDED / NOT DECIDED | the Bullet | the peaks land within 14-22 kpc of the galaxies and the subcluster mass is consistent | subcluster mass inside 300 kpc 2.6 sigma low; peaks within 14-22 kpc | can short by 0.6; alt short by 0.6 | a measured mass of the subcluster's stripped gas | `closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md` |
| G13d | NOT DECIDED / NOT DECIDED | groups at R500 and to turnaround | a baryon census of groups out to turnaround | NO POWER on both rows; the census to turnaround was not reached (GO1, GO2 not evaluable) | - | a baryon census of groups out to turnaround (form B's own kill line) | `closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md` |
| G14 | PASSES / PASSES | CMB era: the record's CMB rows for the framework's content | the record's CMB rows hold for the content; the share 5.41 is fitted to the CMB | primary-CMB likelihood LCDM 3732.7550 vs form B 3732.7558 (Delta 0.0008) | - | the CMB peak, lensing and growth rows hold for the framework's content (a fit, not an independent test) | `closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md` |
| G15 | NOT DECIDED / NOT DECIDED | the registered Gaia DR4 wide-binary label | LAW_FIRST_EXCLUDED if anchor - gamma_hat >= 3 sigma_b; SCREENED_EXCLUDED if gamma_hat - 1 >= 3 sigma_b (PRX1 section 2) | gamma-hat 1.1375 +2.19 sigma from Newton (can) / 1.1575 +2.75 sigma (alt); label UNDECIDED; anchor - gamma-hat = 0.38 / 0.60 sigma_b | can short by 2.62; alt short by 2.402 | a registered post-DR4 sample (D15) whose label separates the law-first and screened readings at 3 sigma_b | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` |
| G16 | NOT DECIDED / NOT DECIDED | the Milky Way's vertical field from pulsar accelerations | kill only if all three readings are excluded at d >= 3 or p < 0.0027 and a comparator survives; no route to PASSES without an equation fixing the cold component's shape around a disc (G16-P) | exact-field reading alone FAILS: 2.0 errors from the K_z row (can) / 3.9 (alt); pulsars 1.9-4.8 sigma | - | D16 (unused accelerations or a published K_z) plus an equation-fixed round shape and a blind pass under G16-P | `closure_2026_12_07/PSR1_pulsar_line_of_sight_accelerations/RESULT.md` |

Three footnotes to the table. (a) G12's number `7.72 vs 7.24` is a comparison with the best
predicted rival halo, not a gate line; the row PASSES on the clause "no row EXCLUDED and LFL1 does
not prefer the rival", and the alt footing prefers form B (7.01 vs 7.24). (b) G13b's `1.095` is the
retained fraction against a ceiling of 1; the row is NOT DECIDED because its deciding mass (a
hydrostatic-free mass at R500) is not on disk, not because the fraction settles it. (c) G2's row is
carried further by QW5_G2_PATH (`617d9d6c70`): the band is a predicted width (no dataset can make
the row PASS), class C_M is impossible on the canonical S4 leg (`1.147` against `1.1614`, gap
`0.0144`), and 12 FXG2 members fail G2 and break G8.

## 4 · Reading the matrix in four groups

### 4.1 The ten passes and the three sub-row passes: the regression surface

| row | margin the record prints | what a new ingredient must not break |
|---|---|---|
| G1 | max `\|Q2\| = 1.9e-34 s^-2` against `5.2e-27`: **2.74e7x** inside | any new long-range term adds a quadrupole at `g_ext = 1.778e-10` |
| G3 | Mars `0.173` of its bound; `gamma - 1 <= 9.8e-14` (can) / `1.3e-13` (alt) | a fifth force at 10 AU |
| G4 | `\|dv/c\| <= 5.1e-32` (can) / `6.2e-32` (alt) | derivative couplings that break `c_T = c` |
| G5 | `slip <= 5.9e-15`; `M_lens/M_dyn = 1` to `6.5e-5` | a new stress that sources a slip |
| G6 | `L* = 25 pc` against the floor `21.7` (can) / `22.9` (alt): **+3.3 pc (15.2%) / +2.1 pc (9.2%)** | a screen that moves the globular-cluster floor |
| G8 | G8a/b/c by criterion B, criterion A FAILS beside; the health domain `H = {0<alpha<2 and (eps>0 or eps<-2/3)}` and the record's point `(0,0)` on the degenerate line (QW5_HEALTH_SCREEN) | a new dynamical scalar must pick a healthy point; P14/P16 select nothing |
| G9 | leaf tilt `1.7e-7` of the bound | a preferred frame from a new length |
| G10a | rms `0.0563` (can) / `0.0558` (alt) against `0.0660`: **1.17x / 1.18x** inside | a shape change that propagates to SPARC |
| G11c | `A = 1.129 +- 0.206` (+0.63 sigma) / `1.035 +- 0.187` (+0.19 sigma) | an amplitude change at isolated lenses |
| G12 | `chi^2 7.72` (can) / `7.01` (alt) against the best halo `7.24` | a new cold component around a disc |
| G14 | likelihood `3732.7558` vs LCDM `3732.7550` (`Delta = 0.0008`); the share is FITTED to the CMB | a change that moves the CMB content; QW5_BOLTZ2's `C_l` floor is not yet delivered (`C1 134.1 vs 0.1`; `L3 corr 0.314 vs 0.98`; `K3 1.014e-2 vs 1e-3`; `K-ISW corr 0.709 vs 0.95`) |
| G0a | static-limit residual `<= 7e-40` | adding a term to the one action requires re-deriving the static limit |
| G7 | no particle species | a particle candidate owes a checked non-detection (decision 12-08b) |

These margins are the real cost of every path in section 5. G1 and G3 are the widest margins in the
record and also the ones a new long-range term attacks first; G6's margin is the narrowest of the
passes (9.2% on alt) and is the one a G2-fixing screen attacks.

### 4.2 The four FAILS

- **G2**, `gamma_v - 1 = 8.1e-6` against the band edge `0.1614` (can) / `0.1917` (alt):
  **19,926x / 23,667x** short. Newtonian on both footings. QW5_G2_PATH adds two structural facts:
  the band is a PREDICTED width, so no dataset can move G2 to a PASS (the only data-facing route is
  retirement, G2-R, which passes G15 and never counts as a G2 pass); and class C_M — a completion
  that keeps the law's two-body kernel and only suppresses it, pooled `gamma = 1 + S(gamma_PQ - 1)`,
  `0 <= S <= 1` — is **PROVED impossible** on the canonical S4 leg: bare law `1.147` against the
  floor `1.1614`, reachable set `[1, 1.147]`, gap `0.0144`. On alt the bare law `1.207` is inside
  the band but the `S = 1` endpoint fails the bins chi2 (`84.5` against `14.067`). MUT1 escapes
  only by redistribution at a fitted `0.0583 pc` length, and breaks G8.
- **G10c**, HCR1 joint `-0.422` (can) / `-0.459` (alt) against the line `-0.10`: **0.322 / 0.359
  dex** short, i.e. 76.3% / 78.2% of the gap still to close. Beside it, the central row: the full
  carrier member's `f_DM(<R_E) = 1.10% / 1.14%` against the SLACS `60.5%` — **55.0x / 53.1x**.
- **G11a**, `+0.142 dex at +6.2 sigma` (can) / `+0.139 at +6.0 sigma` (alt) against the `2 sigma`
  line: **3.1x / 3.0x** over in sigma; to reach 2 sigma the deficit must fall to `0.0458 / 0.0463`
  dex. At `m = 0.90` the positive shells pass CENTRAL c on both footings but fail variant m on both.
- **G13a**, ZN4 `+4.408 / +4.074` (can), `+4.407 / +4.070` (alt) against `|Z| <= 2`:
  **2.2x** over; 54.6% of the Z gap must close. RTG13's easiest cell is `+2.18 / +2.15`, still over.

### 4.3 The NO-GO

**G0b** is not a numerical near-miss but a record no-go with three independent readings, all short:

| reading | number | short by |
|---|---|---|
| `D_3` at the inherited fold surface (QW4_G0B_FLUX) | `0.08570` can / `0.07770` alt | **11.67x / 12.87x** |
| phase-averaged `D_bar` (QW5_G0B_PHASE) | `0.025495` can / `0.023443` alt | **39.2x / 42.7x** |
| whole cosmic share `A5 = 5.41/(C_law/M_b)` (QW5_FORMATION_NORM) | `0.603236` can / `0.546476` alt | **1.66x / 1.83x** |

QW5_FORMATION_NORM also proves the formation-set normalisation is TRANSPORT: delivered charge equals
brought charge exactly, so it selects no amount. The amount is a free initial condition (the owner's
12-10 decision), not a derivable number. The only matching number in the record is the CMB ratio
`5.406976744 / 5.411817368`, which is the FIT itself.

### 4.4 The seven NOT DECIDED

| row | what decides it | number on record |
|---|---|---|
| G10b | a measured IMF/geometry choice on the exact field | `+0.170` can (bootstrap sd `0.127`) vs `0.15`; alt `+0.090` PASSES |
| G10d | stars-only rows with a measured gradient | `+0.210` can / `+0.189` alt vs `0.15` |
| G11b | a repaired KiDS instrument passing its own known answer | row 12 NO POWER; early types `4.9 s_tot` above the layout |
| G13b | a hydrostatic-free mass at R500, good to 10% | retained fraction `1.095 [0.885, 1.259]` |
| G13c | the Bullet subcluster's stripped-gas mass | mass inside 300 kpc `2.6 sigma` low |
| G13d | a group baryon census to turnaround | GO1/GO2 not evaluable |
| G15 | D15, a post-DR4 wide-binary sample | `gamma-hat 1.1375` (+2.19 sigma) / `1.1575` (+2.75); `anchor - gamma = 0.38 / 0.60 sigma_b` |

G16 belongs to both lists: data-only (D16) and framework-movable (an equation fixing the round
shape). Its exact-field reading alone FAILS (`2.0` errors from the K_z row can, `3.9` alt; pulsars
`1.9-4.8 sigma`), and PRX1 section 7 states there is no route to PASSES without the equation.

## 5 · The minimal paths

Nine paths. Each ingredient is DERIVED (a committed lane proves it), DERIVED-SLICE (proved only on
the record's reduced system, with the slice named), POSTULATED (named, with its free parameters
counted and a falsifier), DATA, or RECORD-DECISION. No path uses a ruled-out door (aether vector,
second scalar, new W, gated cold component, velocity-keyed stiffness, mean-field Door B, the
kappa-modulus route, GAS1/ELA1, class F repair, form-B-G).

### P1 · P_FORMATION_DONOR — one formation-normalisation postulate + the carrier as donor

Ingredients: the conserved charge amplitude fixed at `5.41 x` the baryons as a free initial condition
(**POSTULATED**, 1 parameter); the carrier member, annulus plus inner match (**DERIVED-SLICE**, the
record's reduced static equations, Q prescribed, `mu = 198/Mpc`); a matched, spatially assigned donor
debit (**POSTULATED**, 1 parameter).

Gates moved: **none delivered**. The six W1 CENTRAL controls are reproduced 6/6
(`70.5911 / 68.4094 / 72.3518 / 71.8533 / 72.9159 / 68.4512`, max `|z| = 1.88`), but the charge is
the record's own input, so this is a control, not a prediction. G10c gets worse: `f_DM(<R_E)` falls
to `1.10%` against `60.5%`.

Postulates 2. Falsifier: the supply ceiling `m <= 0.78004` at z = 0.3 against the G11a fixed-shape
requirement `m >= 0.836789` (1.0728x over), and the SLACS `55.0x`. Falsifiability 2 (both numbers
already fire). Word: **OPEN (a mechanism producing the profile)**.

This is the parent wave's candidate (i), and the ranking rule puts it 9th because it buys no row and
costs two postulates. The reason is worth stating plainly: the carrier member is a solution, not a
prediction, and the only construction that clears G11a's six W1 CENTRAL tests is the record's own
compensated table — a post-hoc fit that the supply bound already excludes.

### P2 · P_CENTRAL_Q2NEG — a record-supplied central charge profile + the carrier

Ingredients: a central charge profile `Q_in` below `0.12 x_ta` with `q2 = -0.02`
(**POSTULATED**, 1 parameter; the record supplies no profile below `0.12 x_ta`); the carrier member
(**DERIVED-SLICE**). QW5_Q2NEG proves a witness exists that passes its whole frozen battery on all
six cells — including `rho(0+) = +3.34e-3 .. +4.45e-3`, `|p| <= 1.997e-2`, and the join at
`0.20 x_ta` with `dC = 0`, `dCp <= 3.3e-14`, `dCpp <= 1.0e-13`.

Gates moved: **none**. `q2 < 0` changes the sign of the central CHARGE density, not the enclosed
carrier at `R_E`; the K5 clause fixes `Q` at `0.12 x_ta` to the record's value (agreement `<=
6.2e-16`). Beside it, the record's central-redistribution scan (core/RESULT.md) shows that the `f =
1` ceiling reaches the Salpeter median (`30.19%` against `31.0%`, 1.027x) but not Chabrier
(`41.89%` against `60.5%`, 1.444x short).

Postulates 1. Falsifier: `60.5%` needs `C(R_E) = 1.5316 M_b` (from `0.605 = C/(C+M_b)`) against the
member's `1.10%` (55.0x); and the aperture bound (one shared profile gives Chabrier `<= 81/161 =
50.31%` when Salpeter `<= 36%`). Falsifiability 2. Word: **OPEN (a record-supplied central profile)**.

### P3 · P_SYMMETRISER — a definite boundary form making J a theorem

Ingredient: a Kreiss symmetriser supplying the multiplier slot and a uniform lower bound on `|Delta|`
(**POSTULATED**, 0 free parameters; QW5_J_DERIVE names exactly this as the missing ingredient).

Gates moved: **none** — J is not a gate row. What it buys is status: it converts the carrier from a
numerical split into an admissible solution, and so upgrades P1/P2's DERIVED-SLICE to DERIVED. The
kinetic diagonal `(-2a, 0, 0, -sigma_E/8K) = (-1, 0, 0, -1/8)` at `S*` has a 2-D kernel for every
state and every `e`, so the form must carry the missing row span, not the symbol; three admissible
families already fail J with explicit inequalities (F1 rank `2 <= 2 < 4`; F2 rank `4 < 5`; F3
duplicated rows, `|Delta| = 0`), and the thinnest certified margin is `2.189e-05`.

Postulates 1. Falsifier: `det B = 0` at a physical `(s, eta)`. Falsifiability 1 (a derivation not on
disk). Word: **OPEN (the boundary form)**.

### P4 · P_ACTION_TERM — a new action term supplying G0b's flux

Ingredient: a term that sources the law without the conserved charge, holds two lengths, pays the
switch and carries energy away (**POSTULATED**, 2 parameters; JCL1 section 9 is the specification,
OCS1 the no-go).

Gates moved: **G0b** — delivering `D_3 >= 1` means beating `0.08570 / 0.07770` by 11.67x / 12.87x
and `A5 >= 1` (currently 0.603236 / 0.546476, 1.66x / 1.83x). That is one row.

Passes at risk: **seven** — G0a (static limit re-derived), G1 (1.9e-34 vs 5.2e-27, margin 2.74e7x),
G3 (`9.8e-14`, Mars 0.173), G4 (`c_T = c`), G5 (`5.9e-15`), G8 (`H` domain; the record at `(0,0)` is
degenerate), G9 (`alpha1 = alpha2 = 0`).

Postulates 2. Falsifier: OCS1 already fires for the 13-clue class ("no action in the record's 13
clues is both outside the conserved-charge class and switches the law on"); otherwise
`Q2 >= 5.2e-27` or `gamma - 1 >= 9.8e-14`. Falsifiability 2. Word: **OPEN (the term is not written)**.

### P5 · P_G2_DATA — the G2-specific data-side reaudit

Ingredients: D15, a post-DR4 wide-binary sample with its selection frozen before its astrometry is
read (**DATA**, not on disk); G2-R, retirement of G2 as data-contradicted (**RECORD-DECISION**).

Gates moved: **G15** would read PASSES on a `LAW_FIRST_EXCLUDED` label (anchor `- gamma_hat >= 3
sigma_b`; form B predicts `8.1e-6`); **G2** would leave the tally as **RETIRED**, which is not a pass
and is counted as coverage 0 for that row. A `SCREENED_EXCLUDED` label instead fails both.

Passes at risk: G6 (Form B-G's G2 pass is post-hoc at the edge and fails G6).

Postulates 0. Falsifier: D15 not on disk; a SCREENED_EXCLUDED label kills the path; QW5_G2_PATH
proves the data side cannot make G2 PASS at all, so this path can only retire it. Falsifiability 1.
Word: **NOT EVALUATED (D15)**.

This path is the only one with zero postulates, and it still cannot complete: it retires one row and
passes one, leaving G0b, G10c, G11a, G13a, G16 untouched.

### P6 · P_TWO_LENGTH — a second length in the screen

Ingredient: a second length plus a switch width so the boost switches on between 10 AU and 2 kAU and
off above 21.7 pc (**POSTULATED**, 2 parameters; JCL1's "hold two lengths", ALT1's no-go).

Gates moved: **G2** — `gamma_v - 1` must rise from `8.1e-6` to at least `0.1614`: **19,926x**.

Passes at risk: G1 (1.9e-34 vs 5.2e-27; the quadrupole is made by the same anisotropic phantom
density at 0.3-3 `r_M`), G3, G5, G9.

Postulates 2. Falsifier: class C_M is already PROVED impossible on the canonical S4 leg (bare law
`1.147` against the floor `1.1614`, gap `0.0144`), so the two-length screen must also raise the
pooled value by redistribution; 12 FXG2 members fail G2 and break G8; MUT1 survives only at a fitted
`0.0583 pc` length; and the filter at `6.978 kAU` is **641x** below the G6 floor. Falsifiability 2.
Word: **OPEN (the two-length action)**.

### P7 · P_CLUSTER_U — the cluster U-profile with a dynamical realization

Ingredients: `C_S(r) = min(M_b Mph(min(r, r_ta)/r_M), C_rec)` (**DERIVED-SLICE**, FXG13 A3: exact
total, 0 relative error over 1318 cluster calls; Lean `cyl_inside`, `sigma_invisible`); a dynamical
realization of the inward transfer at `f = 1` (**POSTULATED**, 1 parameter; A5 finds none in 144
runs, FDP1 bounds `f <= 1`).

Gates moved: **G13a** — `+4.408 / +4.074 -> +0.551 / +0.328` (can), `-0.299 / -0.447` (alt), all
four cells inside `|Z| <= 2`. VG13's signed interpolation `1.983 / 1.945` and the offset-aware
`2.009 / 1.962` agree. G11a improves to `192.63 / 170.86` but still FAILS (G1M `+5.6 sigma`,
G3M `+6.2 sigma`).

Passes at risk: **four cluster keys** — G-MID-b (`+2.64 / +2.72` can, `+2.46 / +2.56` alt), G-OUT-all
(`-2.04 / -2.08` can, `-2.31 / -2.34` alt), X-COP (mean `+0.192`, rms `0.209` vs `|mean| <= 0.05`,
rms `<= 0.10`), G-MID-T1 (`-2.22` alt). These are key-level, not row-level: the 13 regression rows
are untouched, which is why the ranked table shows 4 conflicts and not 8.

Postulates 1. Falsifier: A5's 144-run family; X-COP and G-MID-b/G-OUT-all. Falsifiability 2. Word:
**PROVED MODULO one named step (the dynamical realization), with that step excluded in 144 runs**.

### P8 · P_DISC_SHAPE — an equation fixing the cold shape around a disc

Ingredients: an equation fixing the round (RM-v) shape (**POSTULATED**, 1 parameter; PRX1 section 7:
"no route to PASSES without an equation fixing the cold component's shape around a disc"); D16
(**DATA**, not on disk).

Gates moved: **G16** — conditional on a blind pass under G16-P.

Passes at risk: G12 (7.72 vs 7.24) and G10a (0.0563 vs 0.0660).

Postulates 1. Falsifier: D16 excludes all three readings at `d >= 3` or `p < 0.0027`. Falsifiability
1. Word: **OPEN (the shape equation)**.

### P9 · P_ALL17 — the maximal named set

All of P1-P8, including the data. Coverage **4**: G0b, G13a, G15, G16 — 3 of the 6
framework-movable rows plus one data row (G15); G2 is retired, not counted. **G10c and G11a still
fail**: no named ingredient fills `R_E`, and the supply ceiling still sits below the fixed-shape
requirement. Postulates **10**. Passes at risk **10**. Falsifiability 2.

This is the honest ceiling of the named space: even taking every postulate on the table, the
framework does not reach 17/17. It reaches 14 passes (10 + 4) with G2 retired, and leaves G10c and
G11a failing.

## 6 · The ranking

### Table P1 · paths, ranked

| rank | path | coverage | postulates | conflicts | falsifiability | falsifier |
|---|---|---|---|---|---|---|
| 1 | P_ALL17 | 4 | 10 | 10 | 2 | the first of G1/G3/G9 to fire; the G11a supply ceiling (1.0728x); the G10c central hole (55.0x) |
| 2 | P_G2_DATA | 1 | 0 | 1 | 1 | D15 label SCREENED_EXCLUDED -> G2 FAILS and G15 FAILS; D15 is not on disk |
| 3 | P_DISC_SHAPE | 1 | 1 | 2 | 1 | D16 excludes all three readings at d >= 3 or p < 0.0027; D16 is not on disk |
| 4 | P_CLUSTER_U | 1 | 1 | 4 | 2 | A5: no dynamical realization in 144 runs; X-COP mean +0.192 / rms 0.209; G-MID-b +2.64; G-OUT-all -2.04 |
| 5 | P_TWO_LENGTH | 1 | 2 | 4 | 2 | class C_M is already PROVED impossible on the canonical S4 leg (bare law 1.147 vs floor 1.1614, gap 0.0144); 12 FXG2 members fail G2 and break G8; MUT1 survives only at a fitted 0.0583 pc length (+-10% kills it); the G2-passing filter at 6.978 kAU is 641x below the G6 floor |
| 6 | P_ACTION_TERM | 1 | 2 | 7 | 2 | OCS1's no-go already fires for the 13-clue class; otherwise Q2 >= 5.2e-27 or gamma - 1 >= 9.8e-14 |
| 7 | P_CENTRAL_Q2NEG | 0 | 1 | 0 | 2 | SLACS f_DM 60.5% needs C(R_E) = 1.5316 M_b (from 0.605 = C/(C+M_b)) against the member's 1.10% (55.0x); the aperture bound gives Chabrier <= 50.31% when Salpeter <= 36% |
| 8 | P_SYMMETRISER | 0 | 1 | 0 | 1 | the kinetic diagonal (-2a, 0, 0, -sigma_E/8K) = (-1, 0, 0, -1/8) at S* has a 2-D kernel for every state and every e; three admissible families already fail J (F1 rank 2<=2<4, F2 rank 4<5, F3 \|Delta\| = 0); the thinnest certified margin is 2.189e-05 |
| 9 | P_FORMATION_DONOR | 0 | 2 | 0 | 2 | the supply ceiling m <= 0.78004 at z = 0.3 against the G11a fixed-shape requirement m >= 0.836789 (1.0728x over); and SLACS f_DM 1.10% vs 60.5% (55.0x) |

The rule is lexicographic, frozen before any number: coverage desc, postulates asc, conflicts asc,
falsifiability desc, id. The checker recomputes it from the fields.

Reading it:

1. **P_ALL17** ranks first on coverage (4) and last on postulates (10) — exactly the trade the rule
   exposes. It is the only path that moves more than one row.
2. **P_G2_DATA** is second with zero postulates: one pass (G15) and one retirement (G2), both bought
   with data that do not exist yet. It is the cheapest path and the least decisive.
3. **P_DISC_SHAPE / P_CLUSTER_U / P_TWO_LENGTH** each buy exactly one row for one or two postulates.
   P_CLUSTER_U ranks above P_TWO_LENGTH because it costs one postulate and its falsifier is already
   firing (grade 2), even though it carries four key conflicts.
4. **P_ACTION_TERM** buys the hardest row (G0b) but puts seven passes at risk — the worst
   conflict count of any path, and the only one that changes the action itself.
5. **P_FORMATION_DONOR, P_CENTRAL_Q2NEG, P_SYMMETRISER** buy no row. They are ingredients, not
   paths, and the ranking says so.

## 7 · The incompatibility, pair by pair

### 7.1 G10c: the central mass against the carrier class

The record's own carrier equations split the charge into a carrier and a polarization. Two scoped
no-gos stand beside this pair. QW5_CARRIER_DYN excludes the HELD family: with `a_c = 0` the radial
equation gives `64/125 <= C(x_ta)/C(0.8 x_ta) <= 1`, and the six stored pairs sit at `+0.2215 /
+0.2210 / +0.2221 / -0.1788 / -0.1783 / -0.1793`, all far below `64/125`. The member used here is the
NON-HELD annulus member, which needs `a_c != 0` and is proved only on `[0.12, 3.5] x_ta`. With the
record's fitted charge (`q2 = 1` exactly, the MOND-critical cusp), a `C^2` carrier with `C(0) =
C'(0) = 0` does not exist at any `eta`: the order-`u^0` balance has no root (QW5_CARRIER_NONHELD).
Every softened cusp `0 < q2 < 1` forces `c4 = -eta^2 q2/(4(1-q2)) < 0`, so the carrier density is
negative near the origin. The only positive-cusp class is `q2 <= 0` — a hole or a negative central
charge density. QW5_INNER_MATCH builds the `q2 = 0` member; QW5_MEMBER_VS_LENS takes that member to
the record's lens estimator and gets `f_DM(<R_E) = 1.10% / 1.14%`. QW5_Q2NEG builds the `q2 = -0.02`
member and passes its own frozen battery, but it does NOT compute `f_DM`: its K5 clause fixes `Q` at
`0.12 x_ta` to the record's value (`<= 6.2e-16`), so the enclosed carrier at `R_E` is unchanged in
order and the hole stands; the exact `f_DM` for the `q2 < 0` member is an open step of that lane.

The data demand `60.5%` Chabrier. The Einstein radius sits 35-164x inside `0.12 x_ta`, deep in the
hole, so no rearrangement of the charge above `0.12 x_ta` can fill it; and the strongest central
redistribution the record's own construction allows (`f = 1`, the whole 5.41 share inside `L`) reaches
`41.89%` Chabrier — still 1.444x short — while meeting Salpeter (30.19% vs 31.0%, 1.027x). The
aperture bound closes the escape: one shared nonnegative profile cannot put both IMF medians within
5 points (Chabrier `<= 50.31%` when Salpeter `<= 36%`).

So the pair is: **a positive-cusp carrier and a 60.5% central dark fraction cannot both hold in the
record's reduced system**, and the only way out is a central component that is not the carrier — a
new ingredient.

### 7.2 G11a: the added mass against the supply

The fixed-shape solution that clears the W1 CENTRAL tests needs `m >= 0.836789` (can) / `0.787286`
(alt) at the `73.683` line. The supply accounting `mF <= A` caps `m` at `0.78004` at z = 0.3 and
`0.52262` at z = 0. So even before donors are assigned, the universal-cold reading is 1.0728x over
the ceiling at the matched lensing epoch and 1.5064x over today. At `m = 0.90` the positive shells
pass CENTRAL c on both footings but fail variant m on both, so the failure is not a shape choice.

This pair is scoped to the fixed shape and FDP1's accounting; a different mass function, a different
reservoir or a demonstrated donor term changes the ceiling. But the record's own next step (CLOSURE
section 1.4) is the donor assignment, and that is exactly where P1's second postulate lives.

### 7.3 G2 against G6: two lengths

G2 needs a boost at 2-30 kAU: `gamma_v - 1` in `[0.1614, 0.1814]` against the measured `8.1e-6`,
19,926x. G6 needs the screen at `L* >= 21.7 pc` (its floor) with `L* = 25 pc` not rejected. Two
G2-passing constructions are on record: MUT1best (canonical, `chi2 10.111`, `S4 1.171875`, `EXT
1.173906`), which is a regression target and a template, not an action — its hi-branch length is
`0.0583 pc` with a fitted exponent, none of its family survives a +-10% change of that length, and
its G8 breaks; and a Gaussian filter at `6.978 kAU`, which passes post hoc at the edge and fails G6
(Form B-G), at 641x below the G6 floor. The suppression-only class is closed outright: class C_M's
reachable pooled set on the canonical S4 leg is `[1, 1.147]`, which does not intersect
`[1.1614, 1.1814]` (gap `0.0144`, QW5_G2_PATH). What remains for G2 is a completion that raises the
pooled value by charge redistribution — the class MUT1 samples — and no natural member of it exists
on record (12 FXG2 members fail G2 and break G8; 0 of 5 mechanisms is a witness). ALT1 states the general result: no one-switch one-variable screen passes G2 and G6 together. The
record's own JCL1 section 9 names the requirement for the way out — "hold two lengths" — and P6 is
that postulate.

### 7.4 G0b is not a numerical pair

G0b is a record no-go: the conserved-charge class delivers at most `D_3 = 0.08570` (8.6%), and the
record's whole share reaches `A5 = 0.603236`. The missing object is an action outside the class, and
OCS1 says the record's 13 clues admit none. P4 is the only path that moves it, and it is the only
path that changes the theory rather than adding a profile.

## 8 · Why no single path exists

1. Six framework-movable rows; the maximum named coverage is 3 of the 6 (P9: G0b, G13a, G16),
   plus one data row (G15). No named ingredient reaches G10c (pair 7.1) or G11a (pair 7.2).
2. G0b's letter needs an action outside the conserved-charge class (P4), which puts seven current
   passes at risk and is excluded in the record's own 13-clue class by OCS1.
3. G2 needs a second length (P6), which puts G1/G3/G5/G9 at risk; G6's margin is 9.2% on alt.
4. G16 needs an equation that does not exist, plus D16. G15 needs D15.
5. The minimal all-gates set is therefore P9 plus a central component that is not the carrier and a
   supply mechanism that beats `m >= 0.836789` — more than the ten postulates P9 already counts.

The verdict is **INCOMPATIBILITY** in the named space, and **OPEN** outside it. Stated as one
sentence: *the record's carrier equations can supply the outer halo or the central dark mass, not
both; its supply accounting cannot fund the outer mass the G11a solution needs; and its screen cannot
hold one length for G2 and G6 at once.*

## 9 · What would change the verdict

| finding | breaks which pair | what it must deliver |
|---|---|---|
| a record-supplied central profile with a positive carrier | 7.1 | `f_DM(<R_E)` at the SLACS median `60.5%` Chabrier / `31.0%` Salpeter, with `rho >= 0` and `\|p\| < 1` |
| a different population accounting or a demonstrated donor term | 7.2 | `m >= 0.836789` funded at z = 0.3 without double counting |
| a two-length action that keeps the quadrupole | 7.3 | `\|Q2\| <= 5.2e-27` and Mars within its bound while `gamma_v - 1 >= 0.1614` |
| an action outside the conserved-charge class | 7.4 | `D_3 >= 1` with a matched donor debit and energy balance, not excluded by OCS1 |
| D15 / D16 | not a pair | a registered label / a blind shape grade |

## 10 · Open steps, named

1. A central charge profile that admits a positive carrier AND reaches `60.5%` at `R_E` — none on
   record; QW5_Q2NEG's `q2 < 0` class changes the sign of the charge density, not the enclosed mass.
2. A supply/donor mechanism that funds `m >= 0.836789` at z = 0.3 — the record's ceiling is 0.78004.
3. A two-length screen with a protected quadrupole — JCL1 section 9, ALT1.
4. An action term outside the conserved-charge class — OCS1 excludes the 13-clue class.
   On the binary side the suppression-only class C_M is closed (canonical S4, gap 0.0144); what is
   wanted is a redistribution mechanism, and no natural member is on record.
5. The class-J boundary form (P3) and the global stationarity of `F[C,Q]`.
6. D15 and D16.
7. QW5_BOLTZ2's `C_l` floor at the tight-coupling switch (`C1 134.1 vs 0.1`), which G14 currently
   passes on the fitted content, not on a delivered solver.

## 11 · Files and how to rerun

- `gate_paths_build.py` → `gate_paths.json`, `gate_paths_build.out` (the matrix and the paths).
- `gate_paths_numbers.py` → `gate_paths_numbers.out` (every ratio quoted above).
- `gate_paths_tables.py` → `gate_paths_tables.out` (the tables in sections 2, 3 and 6).
- `gate_paths_check.py` → exit 0 on `gate_paths.json` and every control, exit 1 on every twin.
- `gate_paths_make_twins.py` → `twins/T1..T7`, `twins/controls/C1..C4`, `twins/twins.json`.
- `gate_paths_report.py` → this file, assembled from the body and `gate_paths_tables.out`.

From this folder:

```
python3 -B gate_paths_build.py > gate_paths_build.out
python3 -B gate_paths_numbers.py > gate_paths_numbers.out
python3 -B gate_paths_tables.py > gate_paths_tables.out
python3 -B gate_paths_check.py
python3 -B gate_paths_make_twins.py
python3 -B gate_paths_report.py
```

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
