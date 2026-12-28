# DRV1 result: SPINE CLOSED NO, SPINE COMPLETE NO (A27). kappa, X and L* are FITTED

**Addendum A27 (2026-12-27; criteria `FROZEN_CRITERIA_A27.md`, origin ad7f8f3c40): SPINE CLOSED: NO. SPINE COMPLETE: NO.**
Row S18, the black hole of action (A), was graded once more and stays OPEN. Counts unchanged (35 rows): 28 PROVED / 0 PROVED-DISCRETE /
1 COMPLETE-WITH-NUMERICS (S13d) / 2 POSTULATE (P14, P16) / 1 FITTED / 3 OPEN (S12d, S14b, S18). No gate word moves.
- New in Lean: what light does around the hole, for every ray, in any plane, followed as far as it goes. From far away it falls in and ends at the
  centre if it is aimed closer than 3 sqrt 3 M, turns outside r = 3M and leaves if it is aimed wider, and winds down to r = 3M for ever if it is aimed
  at exactly that. Light that moves inward at r = 3M or nearer always falls in. It is the textbook result, for Lambda = 0.
- **Why the row stays OPEN:** the graded sentence says that the row's own clock "exists where f is at most 1". If M and Lambda have opposite signs, that is
  false at the one radius where f = 1 (`DRV1.A27.pgCorner`). The hole itself, with M > 0 and Lambda >= 0, is not touched. A27's rules were one sentence,
  OPEN if it is false anywhere, and no further proposal of this row by DRV1.
- New in Lean too: which smooth round clocks the hole allows, if and only if. With that a second mistake of A26 is corrected: its clause on
  clocks left one out, and did not say that it spoke of round clocks. A26 had taken the first point for one of wording.
- It is the hole of ordinary gravity, so the row is no evidence for or against the law of galaxies. The action on record since 26 December is
  another one. That the hole is stable is not claimed.
- Checks V0 to V6, all PASS: 73 of 73 modules from source, 66 declarations on the standard three axioms, 0 sorry, sixteen altered statements refused, the two
  old clauses proved false. One reader attacked sentence and statements before the freeze; a second one found the false clause after it, and nothing
  wrong on light.
- What is left: S12d, S14b and S18. Two patches of 22 December for the first two are not graded; both propose OPEN themselves.

**Addendum A26 (2026-12-27; criteria `FROZEN_CRITERIA_A26.md`, origin e09675f3a6, and `FROZEN_CRITERIA_A26B.md`, origin 79bb283797): SPINE CLOSED: NO. SPINE COMPLETE: NO.**
Row S18, the black hole of action (A), was graded again and stays OPEN. The counts are A25's: 28 PROVED / 0 PROVED-DISCRETE / 1 COMPLETE-WITH-NUMERICS /
2 POSTULATE (P14, P16) / 1 FITTED / 2 OPEN (S12d, S14b), plus S18 OPEN. No gate word moves.
- Now proved in Lean: the hole of ordinary gravity (Schwarzschild-de Sitter) solves the action on all of space but the centre, and with P = 0, no
  multiplier and no matter it is the only round solution that stays the same while a clock of unit rate runs. For Lambda > 0 there is one exception, a
  space of constant area radius. How fast the clock falls is not fixed by the equations.
- What keeps the row open: the last clause of the graded sentence, on light rays, is false for rays that start between the horizon and r = 3M, and the
  rules allowed no further sentence. What light from far away does is not fully in Lean. No step of the spine uses it.
- Checks, all PASS: 73 of 73 modules from source, 39 declarations on the standard three axioms, 0 sorry, ten altered statements refused, three more
  proved false. The independent reader found three false clauses, two in the first frozen sentence and one in the second.
- Two patches of 22 December (for S12d and S14b) are not graded yet.

**Addendum A25 (2026-12-27; criteria `FROZEN_CRITERIA_A25.md`, origin 08de8c5219): SPINE CLOSED: NO. SPINE COMPLETE: NO.** Row S2b is now PROVED (was OPEN):
a body alone in all of space has one field, with a C^1 potential, and it is the state of rest of form B's static action. 28 PROVED / 0 PROVED-DISCRETE /
1 COMPLETE-WITH-NUMERICS / 2 POSTULATE (P14, P16) / 1 FITTED / 2 OPEN (S12d, S14b), plus S18 OPEN. No gate word moves.
- Lanes FEX1, FEX5 and FEX6 had proved this for the law's equation. The tie to the action on all of space was missing; A25 proves it in Lean.
- Scope: matter bounded, nowhere negative and zero outside some ball, with nothing else pulling from far away; bodies at rest only. Six limits are printed
  in the row.
- Checks, all PASS: 55 of 55 modules from source, 30 declarations on the standard three axioms, 0 sorry, fifteen altered statements refused, two more
  proved false, one independent reader.
- Three patches of 22 December (for S12d, S14b and S18) are not graded yet.

**Addendum A24 (Carl's decision 2026-12-27; criteria `FROZEN_CRITERIA_A24.md`, origin 7aa36e9da2): SPINE CLOSED: NO. SPINE COMPLETE: NO.** Row S10c-disc is
now PROVED (was PROVED-DISCRETE): when the grid of the disc solver is refined, its answer goes to the law's (lane GRD1, Lean). 27 PROVED / 0 PROVED-DISCRETE /
1 COMPLETE-WITH-NUMERICS / 2 POSTULATE (P14, P16) / 1 FITTED / 3 OPEN (S2b, S12d, S14b), plus S18 OPEN. No gate word moves.
- Met: A11's line for this row, Gamma-convergence in Lean, for the solver's own lattice. Not met to the letter: A9's clause that the scope be the whole of
  the step's use. Seven points outside the theorem are printed in the row; the word is Carl's decision with them beside it.
- Checks, all PASS: 39 of 39 modules from source, 21 declarations on the standard three axioms, 0 sorry, five altered statements refused, the energy in Lean
  equal to the program's on 473 of 473 grids.
- Six patches of 22 December for S2b, S12d, S14b and S18 are not graded yet.

**Addendum A23 (Carl's decision 2026-12-12; criteria `FROZEN_CRITERIA_A23.md`): no count or word changes. Sub-statements added outside the counts: S2b existence and uniqueness of the form B minimiser on every bounded measurable domain; S18 Lambda > 0 horizon structure (qwen_4_push lanes QW5_S2B_MULTID and QW5_B7_LAMBDA, rebuilt from source, 235 theorems, standard axioms only). S2b on R^3 and S18 stay OPEN.**

**Addendum A22 (Carl's decision 2026-12-11; criteria `FROZEN_CRITERIA_A22.md`, origin 057cb19f07): SPINE CLOSED: NO.
SPINE COMPLETE: NO.** Consolidation: SOB1 A7 and A8 (S2b), ELV1 A3 (S14b on R^3) and HCK1 A3 (P18M health) verify and
are applied. No count or word changes: 26 PROVED / 1 PROVED-DISCRETE / 1 COMPLETE-WITH-NUMERICS / 2 POSTULATE (P14,
P16) / 1 FITTED / 3 OPEN (S2b, S12d, S14b), plus S18 OPEN.
- Checks: 86/86 + 10/10 declarations on the standard three axioms; six patch modules recompiled from source, 0
  errors; 0 sorry; four mutants fail; peak RSS 5.78 GB (own-tree watchdog).
- S2b: existence on R^3 OPEN; coercivity, the l = 0 Hardy and uniform bound, the box step and Minty PROVED as
  sub-statements; open: the function space (Mathlib), Browder-Minty (UNREAD), the 3-D bound, the H^1_loc glue, decay.
- S14b: on R^3 gapless health PROVED as sub-statements (energy identity / conservation / coercivity, Hardy, the
  Morawetz identity and bulk); integrated decay OPEN (`MorawetzIntegration` is the decay bound itself, A22-D2).
- S12d: P18M H1 FOUND in W_g for an isolated mass, not tied when embedded; R1 SAFE; H3 NOT DECIDED; H4 CTS1 PASSES,
  constant branch NOT DECIDED. Candidate, not adopted.
- S18: GCW1 recorded as information. Flag (not graded): HIL1's criteria disclose that BHS1 A7's `VarOK` may be the
  zero class, which would make S18-chart's integrated statements vacuous (A22-D4).
- The closure checklist (S2b, S12d, S14b, S18, P14, P16; each item typed missing proof / missing Mathlib piece /
  named unread classical theorem / postulate for data) is in SPINE.md section A22.

**Addendum A21 (Carl's decision 2026-12-11; criteria `FROZEN_CRITERIA_A21.md`, origin ee1070d746): SPINE CLOSED: NO.
SPINE COMPLETE: NO.** No count or word changes (26 / 1 / 1 / 2 / 1 / 3 OPEN; S18 OPEN). Checks: 13/13 + 12/12
standard axioms, 0 sorry, peak RSS 5.81 GB; both mutate twins fail.
- **S18 (BHS1 A10): OPEN.** S18-chart keeps A20's reading-2 word.
  - New sub-statement PROVED (Lambda = 0): the PG clocks have no limit at the bifurcation sphere and cannot be
    glued, so S18-chart is black-hole-branch only.
  - The extension with another clock is NOT DONE IN LEAN.
- **S12d (HCK1 A2): OPEN.** P18M health:
  - H1 CONSISTENT IN CLASS W, NOT TIED TO L*;
  - H2 MET FOR P = 0 INSIDE (Lean on the finite-dimensional reduction, sympy field level), R1 OPEN;
  - H3, H4 NOT RUN.

  Candidate, not adopted.

**Addendum A20 (Carl's decision 2026-12-11; criteria `FROZEN_CRITERIA_A20.md`, origin 5e59bf63e4): SPINE CLOSED: NO.
SPINE COMPLETE: NO.** No count or word changes (26 / 1 / 1 / 2 / 1 / 3 OPEN; S18 OPEN). Checks: 21/21 + 9/9 standard
axioms, 0 sorry, peak RSS 5.75 GB; copy audit clean; HCK1 MUTATE fails.
- **S18 (BHS1 A9): OPEN under A9.**
  - Reading 2: S18-chart PROVED MODULO NAMED CLASSICAL THEOREM (Carroll (4.66); Hilbert 1915), now on
    {r > 0, f < 1} off the axis, per fixed s. This covers the black-hole horizon and interior and, for Lambda > 0,
    the cosmological horizon and beyond.
  - Not certified: r = 0, the axis, the f = 1 level, the bifurcation sphere and second exterior, the glued
    extension.
- **S2b (SOB1 A6): OPEN.** R^3 uniqueness PROVED as a sub-statement (C^1, decay class; SOB1 D25, D26).
  - Existence is the Prop `ExistsR3`, so A14's word does not apply.
  - P2 is unchanged: it has no clause at infinity.
- **S12d (HCK1 A1): OPEN.** Residual (e) now reads NO-GO IN CLASS Z (Lean implication from Z1-Z4; Z3 and E_tau are
  sympy).
  - Class S completion: candidate P18M, not adopted; postulates stay 2.
  - Health checks H1-H4 come before any test.

**Addendum A19 (Carl's decision 2026-12-11; criteria `FROZEN_CRITERIA_A19.md`, origin b10f1ee23e): SPINE CLOSED: NO.
SPINE COMPLETE: NO.** No count or word changes (26 / 1 / 1 / 2 / 1 / 3 OPEN; S18 OPEN). Check: 8/8 standard axioms,
0 sorry, peak RSS 5.73 GB.
- **S18 (BHS1 A8): OPEN under A9** (cited theorem as hypothesis; no domain-restricted PROVED in A9).
- **Reading 2: S18-chart PROVED MODULO NAMED CLASSICAL THEOREM** (Carroll gr-qc/9712019 eq. (4.66); Hilbert 1915),
  outside the counts.
  - Both of A18's conditions are met. The premise is `HilbertIntegrated` alone, at an equation-level locator from a
    copy the coordinating session read (BHS1's D52), and it is no broader than (4.66).
  - Scope: (A)'s action is stationary on the chart domain between the horizons, off the axis, for every gamma_L,
    Lambda, M, mu_K. The horizon and the interior are not certified.

**Addendum A18 (Carl's decision 2026-12-10; criteria `FROZEN_CRITERIA_A18.md`, origin 5317dffd6c): SPINE CLOSED: NO.
SPINE COMPLETE: NO.** No count or word changes (26 / 1 / 1 / 2 / 1 / 3 OPEN; S18 OPEN). Check: 7/7 standard axioms,
0 sorry, peak RSS 5.73 GB.
- **S18 (BHS1 A7): OPEN under A9.**
  - D41 is now proved in Lean: first variation, chart identity with explicit flux, divergence integral zero, and the
    d/d eps-integral interchange.
  - The one statement outside Lean is the cited `HilbertIntegrated`.
  - Certified on the chart domain between the horizons, off the axis.
- **A14's word does not apply, on the locator alone.** The premise condition is met, but the Hilbert citation is
  page-range and section-level, with no theorem or equation number. This is consistent with A16 on Necas ch. 1.
  - Route: quote one theorem or equation number from a copy actually read.

**Addendum A17 (Carl's decision 2026-12-10; criteria `FROZEN_CRITERIA_A17.md`, origin 561f0950d7): SPINE CLOSED: NO.
SPINE COMPLETE: NO.** No count or word changes (26 / 1 / 1 / 2 / 1 / 3 OPEN; S18 OPEN). Check: 18/18 standard
axioms, 0 sorry, peak RSS 5.73 GB.
- **S18 (BHS1 A6): OPEN under A9, reason narrowed.** All matter variations of (A) are now Lean derivatives, and the EL
  operators vanish on the PG SdS chart for every gamma_L, Lambda, M, mu_K. Outside Lean: `HilbertVariation`, and D41
  (the Euler-Lagrange integration-by-parts theorem, built into `SolvesA`).
- **A14's word does not apply.** D41 counts as a second premise, and Hilbert's variation has no locator in the file.
  - Reading 2: equations and matter variations PROVED on the chart; Hilbert and the EL theorem outside Lean.
- Beside: FDP1 A1 6f9eac78fa (a_c - g = S_x exact; TRANSFER FORBIDDEN for any W, m uniform).

**Addendum A16 (Carl's decision 2026-12-10; criteria `FROZEN_CRITERIA_A16.md`, origin 7b965b9023): SPINE CLOSED: NO.
SPINE COMPLETE: NO.** No count or word changes (26 / 1 / 1 / 2 / 1 / 3 OPEN; S18 OPEN). A14's word applies to neither
row. Check: 17/17 standard axioms, peak RSS 5.73 GB.
- **S18 (BHS1 A5): OPEN under A9, reason narrowed.** The full 4-D equations of (A) vanish on the PG SdS chart in Lean,
  with no Palais step, for every gamma_L, Lambda, M, mu_K. The only premise left is `CovariantELForm`.
  - A14's word does **not** apply: Hilbert's variation plus CAS-checked mu_K and P variations.
  - Reading 2: covariant equations PROVED on the chart; EL identification = named premise.
- **S14b (SOB1 A4): OPEN under A9; residual replaced.**
  - Reading 2: **S14b-T3 PROVED (T^3 only, constant media, outside the counts)**.
  - Bounded domains: A14's word does **not** apply. There is an extra medium-bound hypothesis and no theorem number,
    and `chain_modulo_formDomain` uses neither the Poincare bound nor the weak gradient of `FormDomain`.
  - R^3: OPEN.
- Beside: DCS1 aa4f65ce5e (mu_K = 0 removes A13's wall; sector EXCLUDED by data), KGD1 e9b4b6a8fe (kappa 1/2 vs
  0.4607 NOT DECIDED), FDP1 b5a2b2fa16 (Model U transfer forbidden under linear response, f <= 1).

**Addendum A15 (Carl's decision 2026-12-10; criteria `FROZEN_CRITERIA_A15.md`, origin 118e6c2398): SPINE CLOSED: NO.
SPINE COMPLETE: NO.** No count or word changes (26 / 1 / 1 / 2 / 1 / 3 OPEN; S18 OPEN).
- S18 (BHS1 A4): **OPEN under A9**, with a new reason: the reduced EL is Lean (gamma_L kept, every L*), and the
  covariant step is the named premise `PalaisStaticSpherical`. A14's disclosed word does **not** apply: the premise
  bundles Palais 1979 with a CAS-checked restriction. Reading 2: reduced EL PROVED; covariant step = named premise.
- S12d (HCK1): **OPEN, unchanged**; residuals (e) and (f) replaced. P18 is inconsistent for moving sources at
  mu_K != 0; P18H gives linear GR; Mars bounds mu_K <= 1.417e5 / Mpc on the static reading; P18 data word NOT DECIDED.

**Addendum A14 (Carl's decision 2026-12-10; criteria `FROZEN_CRITERIA_A14.md`, origin 88edf9acbc): SPINE CLOSED: NO.
SPINE COMPLETE: NO.** No A9 count or word changes (26 / 1 / 1 / 2 / 1 / 3 OPEN; S18 OPEN).
- SOB1 A3 applied to S2b's residual. **Reading 1 (A9 words, the row word): S2b OPEN** (narrowed: R3-H discharged given
  rho in H^1_0; on boxes C^1 modulo Lieberman 1991 Thm 1.7; non-box domains open). **Reading 2 (disclosed A14-only
  word, outside the counts): S2b-box PROVED MODULO NAMED CLASSICAL THEOREM.** S14b unmoved (OPEN).
- Form B's own flux with mu_K != 0 on boxes (`DRV1/FormBMass.lean`; 26 theorems, standard axioms, 0 sorry; MUTATE M1,
  M2 fail): **PROVED (existence, mu_K^2 < lambda_1)**, with weak EL; above the window unbounded below (PROVED);
  **UNIQUENESS FAILS (PROVED, witness rho = 0)**: for every mu_K > 0 the empty box's minimiser is a nonzero field +-u.

**Addendum A13 (Carl's decision 2026-12-10; criteria `FROZEN_CRITERIA_A13.md`, origin f848593438): SPINE CLOSED: NO.
SPINE COMPLETE: NO.** No A9 count or word changes (26 / 1 / 1 / 2 / 1 / 3 OPEN; S18 OPEN). The mu_K != 0 static
sector in Lean (`DRV1/MassShift.lean`, `DRV1/ChainClosureMuK.lean`; 16 theorems, standard axioms, 0 sorry; MUTATE
M1, M2 fail):
- Window theorem (any real Hilbert space), SOB1 boxes with constant mu, weak EL, `chain_closure_muK`:
  **PROVED (mu_K != 0, inside the well-posed window)**, window mu_K^2 < mu lambda_1, lambda_1 = pi^2 sum 1/L_i^2.
- Sharp converse (constant mu): above the window no minimiser; at the edge never a unique one: **PROVED**.
- Form B's own flux with mu_K != 0, and A8's f_B lattice: **OPEN** (mu_min = 0 at nulls; window empty).
- Physical window: at the adopted mu_K (1e9 / Mpc), L_max = 1122 AU; the solar system is inside, SPARC discs, HUDs,
  groups and clusters are outside on both footings (also at the BBN floor); all inside only at the KiDS-host ceiling.

**Addendum A12 (Carl's decision 2026-12-10; criteria `FROZEN_CRITERIA_A12.md`, origin 9891f9504e): SPINE CLOSED: NO.
SPINE COMPLETE: NO.** No count or word changes: 26 PROVED, 1 PROVED-DISCRETE, 1 COMPLETE-WITH-NUMERICS,
2 POSTULATE (P14, P16), 1 FITTED, 3 OPEN (S2b, S12d, S14b); S18 OPEN (4 with S18).
- S18: BHS1 A3 applied; Schwarzschild-de Sitter on the Painleve clock is exact for every gamma_L >= 0; still a sympy
  reduction, OPEN.
- P14's reason corrected: A2's weak free-radius shells exist only at gamma_L = 0 (BHS1 A3); at the fitted L* the
  screen is (A)'s stiffened held clock, and P14 is the radius step standing in for it. Word POSTULATE.
- Erratum: `drv1_a1_regress.py` footing labels were swapped; fixed forward, rerun (`drv1_a1_regress_erratum.out`):
  all PASS, only two label-exchanged numbers move; no other `drv1_*.py` has the swap.
- ENTROPY1 (rebuilt: 35/35 standard axioms, mutant fails, Python 66/66, twins fail): no-go note beside P6.
- J3: sign agrees; scope gap recorded: the PROVED static-field rows are (A)'s mu_K = 0 sector.


**Addendum A11 (Carl's decision 2026-12-10; criteria `FROZEN_CRITERIA_A11.md`, origin 7e46b39304): SPINE CLOSED: NO.
SPINE COMPLETE: NO.** A9's words, not moved; 34 rows: 26 PROVED, 1 PROVED-DISCRETE, 1 COMPLETE-WITH-NUMERICS,
2 POSTULATE (P14, P16), 1 FITTED (L*), 3 OPEN (S2b, S12d, S14b); new row S18 (static hole) OPEN, so 4 OPEN over 35.
- P14 does NOT drop to "derived with FITTED L*": (A) admits the screened structure as a weak solution for every R
  (BHS1 A2), but the unique regular static clock is the held one (BHS1 A1) and nothing in (A) selects the branch,
  the weak class or R = L*. P14 is restated as exactly that selection. The S12b flag is RESOLVED by Carl's decision (2026-12-10): P14 stays POSTULATE as A9's words grade it;
  SKY1's PROVED (PARTIAL) relabel is not applied. Cross-lane conflict flagged: SKY1 puts L* in (A)'s gamma_L F(Pi); BHS1 drops
  gamma_L from its reductions.
- S2b stays OPEN, narrowed by SOB1: continuum AQUAL on boxes PROVED (existence, uniqueness, weak EL, Poincare,
  Rellich, H^1_0 membership, H^2_loc and the a.e. field equation off nulls); residual R3-H, R4-H, non-box domains.
- S10c-disc stays PROVED-DISCRETE (no Gamma-convergence). S14b stays OPEN (HLT1 non-FRW text; SOB1 box analogues;
  SKY1's conjugate pair closed as ARTEFACT). S12d stays OPEN (BHS1 notes; 3-D moving case with shells OPEN).
- S18 (BHS1): Schwarzschild-de Sitter on a Painleve clock; Lean algebra only, the EL reduction is sympy: OPEN.
- Consequence rows C1 r_M, C2 King M-sigma, C3 T_H(a0), C4 the 7a Newtonian-limit bound: PROVED in Lean relative to
  the postulates they cite (C2 also needs a King tracer and Eddington balance, named as antecedents).
- One closure theorem `DRV1.CC.chain_closure`: hypotheses = FormB (P1, P5-P7, P11; kappa, X, L* FITTED),
  StaticSphere (P2-P4), Background (P9, P10), P8, P14Screen, P16Joint; explicit antecedents R3-H, R4-H, the KM3 PPN
  equations, Eddington balance. 20 conjunct groups. Axioms [propext, Classical.choice, Quot.sound]; twins M1 (drop
  StaticSphere) and M2 (drop P14Screen) fail as predicted. Build peak RSS 3.4 GB.


**Addendum A10 (Carl's decision 2026-12-10; criteria `FROZEN_CRITERIA_A10.md`, origin 4db953bd9c; amendment
`FROZEN_CRITERIA_A10_AMENDMENT_V2F.md`, origin c065921872): SPINE CLOSED: NO. SPINE COMPLETE: NO.** 26 PROVED,
1 PROVED-DISCRETE (S10c-disc), 1 COMPLETE-WITH-NUMERICS (S13d, P17), 2 POSTULATE (P14, P16), 1 FITTED (L*),
3 OPEN (S2b, S12d, S14b). A9's words not moved.
- S10c-disc -> PROVED-DISCRETE. Variational solver (`drv1_a10_var.py`): Newton on A8's lattice energy
  E = sum_f w_f (a0^2 / 8 pi G) f_B(|g_f| / a0) + sum_c M_c phi_c with HLZ1's face field, plus (amendment V2F)
  zero-normal faces on the symmetric plane, axis and Neumann sides. Lean `DRV1.VAR.variational_lattice_existsUnique`
  (A8's existence + uniqueness transferred through the normal-difference rows). V2 identity 4.3e-16 (line 1e-12;
  Picard twin 0.98 FAILS as predicted); V3 uniqueness 2.3e-16 / 6.3e-15 (line 1e-9); V4 controls K0a 1.9e-4,
  K0b 1.8e-4, K0c 1.2e-4 (line 1e-3). The frozen functional (no boundary faces) FAILED V4 (K0a 1.5e-2, K0b 0.12);
  recorded. Graded rows rerun (`a10_rerun/`): V1 passed on 921 of 954 solves; the 33 misses (32 HUD rows in the
  hz0.05 and Rg1.5 variants, AGC canonical hz0.05) are listed and not used, as frozen (`drv1_a10_used.out`). Words:
  SPARC K3 0.0068 / 0.0074 dex vs QX8 (HLZ1 0.0070 / 0.0074), G10a NEGLIGIBLE; HUD median S_A primary -0.0064 /
  -0.0065 (shift 0.0000 vs HLZ1), BOUNDED both footings (used rows; Rg1.5 -0.024); AGC 114905 +0.0022 at 9.9 kpc,
  NEGLIGIBLE; MW K_z AQUAL band 70.86-84.94 / 75.02-89.35 vs HLZ1 70.84-84.92 / 75.00-89.33, NEGLIGIBLE.
  **No HLZ1 word changes.** Residual for COMPLETE: the continuum limit (Gamma-convergence).
- S13d -> COMPLETE-WITH-NUMERICS. R3n3 (CAMB 1.6.6, late radiation truncation off, accuracy boosts): Newtonian
  cold-sector continuity and Euler residuals max 1.03e-6 over k 0.001-0.5 and eta 50-14000 Mpc (line 1e-3); twin
  theta = -k v 2.0 FAILS as predicted. C_l production vs R3n3: TT 0.018, EE 0.026, TE 0.019 cosmic variance (line
  0.1). R3n and R3n2 counted as failures. P17 names the Boltzmann physics and recombination as integrated.
- S2b, S14b: the Mathlib definitions that would close them are listed in SPINE.md (H^1_0, Poincare, weak lsc /
  Mazur, Rellich, C^{1,alpha} regularity; closed forms, Kato's representation theorem, Friedrichs extension).
- S12d: candidate P18 (held clock) written for Carl's decision, not adopted; it would pose the moving-source case,
  not the sympy variation.
- Lean: DRV1/Variational.lean, 2 theorems; 351/351 audit lines, all on standard axioms (2 sizeOf_spec need none);
  MUTATE control + M1 MATCH (`drv1_a10_mutate.out`). Build peak RSS 0.2 GB. Rerun peak RSS 7.9 GB (HUD stage):
  above the 6 GB line, disclosed (A10-D5).


**Addendum A9 (Carl's decision 2026-12-10; criteria `FROZEN_CRITERIA_A9.md`, origin caee3c3eb9; amendment
`FROZEN_CRITERIA_A9_AMENDMENT_R3n2.md`, origin 9f5ddf2f0c): SPINE CLOSED: NO. SPINE COMPLETE: NO.** One word per
row (final table in SPINE.md): 26 PROVED, 0 PROVED-DISCRETE, 0 COMPLETE-WITH-NUMERICS, 2 POSTULATE (P14, P16),
1 FITTED (L*), 5 OPEN with named residuals (S2b, S10c-disc, S12d, S13d, S14b).
- R1 (A8) stays FAIL as frozen (1.05e-12 vs 1e-12). R1n-a (float64 conditioning line 2.9e-12, not blind): PASS.
  R1n-b (mpmath equation identity, blind): HLZ1's no_transverse residual map = -4 pi G dE/du to 6.3e-14: PASS;
  twin (default transverse map) 2.1: FAILS as predicted (`drv1_a9_r1n.out`).
- S10c-disc stays OPEN: the one variational solver mode is not used for any scorecard AQUAL row and is anisotropic
  (HLZ1's M2: K0a 10 % off); the production solvers are non-variational. Radial case closed exactly: the radial
  lattice equals the continuum law at its faces (Lean `DRV1.CL.radial_lattice_law`; R2n mpmath 2e-30; twin with
  midpoint cell masses 6.9 %: FAILS as predicted; `drv1_a9_radial.out`).
- S13d stays OPEN: R3n FAILED as frozen (the API returned synchronous variables); R3n2 FAILED (CAMB 1.6.6 Newtonian
  cold-sector Euler residual 2.0e-2 vs 1e-3; continuity 1.5e-5; the Euler spike sits at k eta 15-80 and falls
  below 1e-5 for eta >= 1000 Mpc: post-hoc `drv1_a9_camb_posthoc.out`, cause not confirmed). P17 not named.
- S2b, S12d, S14b: residuals named (continuum existence/regularity; sympy covariant variation + held clock NOT
  DERIVABLE; Sobolev / Friedrichs / KM1 sympy).
- Lean: DRV1/Closure.lean, 2 theorems; 349/349 on standard axioms; MUTATE control + M1 MATCH (`drv1_a9_mutate.out`).
  Build peak RSS 2.9 GB.
- Next residual with the most reach: a consistent variational AQUAL solver (cell / element gradient; A8's Lean
  covers it) and the regrade of the G10a / G16 AQUAL rows.


**Addendum A8 (Carl's decision 2026-12-10; criteria `FROZEN_CRITERIA_A8.md`, origin 2d47089dd5): DISCRETE AQUAL
PROVED; SPINE PARTIAL. Form B's lattice AQUAL functional has exactly one minimiser, and it satisfies the lattice
EL equations. The continuum step is not closed, so S10c-disc stays PROVED (PARTIAL). Counts unchanged: 26 PROVED,
5 PROVED (PARTIAL), 2 POSTULATE, 1 POSTULATE-FITTED.**
- Functional (`DRV1/Lattice.lean`): E(u) = sum_k w_k f(|G_k u + g_k|) + <c, u> on R^N, f(t) = F(t^2) =
  t^2 - 2 t + 2 log(1 + t); G_k linear lattice gradients (any d: face differences, d = 1, or cell gradients), w_k > 0,
  Dirichlet data in g_k, c the cell masses. `Poinc`: no nonzero u has all lattice gradients zero.
- L1: f strictly convex and strictly increasing on [0, inf) (f'(t) = 2 t^2/(1 + t)); f(t) >= M t - (M + 2)^2/4 for
  every M; f(|v|) = Fabs(|v|^2). Growth: f ~ 2 t^3/3 in the deep regime, ~ t^2 in the Newtonian one, so the continuum
  space is H^1.
- L2 (`mid_le`, `mid_lt`): v -> h(|v|) midpoint convex, strictly at v != w (Euclidean norm strictly convex).
- L3 (`poinc_bound`, `latE_coercive`, `latE_exists`): E(u) >= |u| - D; a global minimiser exists, for any profile
  continuous on [0, inf) with superlinear growth.
- L4 (`latE_unique`, `formB_lattice_existsUnique`): at most one minimiser for any strictly convex, strictly
  increasing profile; exactly one for form B's.
- L5 (`formB_lattice_EL`): sum_k 2 w_k mu(|v_k|) <v_k, G_k z> + <c, z> = 0 for every z, v_k = G_k u + g_k: with d = 1
  the two-point-flux equations sum_f T_f mu(|grad|_f/a0)(u_nb - u_c) = 4 pi G M_c. Nulls are covered (ELV1's Fabs/FdB).
- Continuum residual (named, not in Mathlib): H^1 with Dirichlet traces; the Poincare inequality; weak lower
  semicontinuity of the convex integrand; Rellich compactness; lattice-to-continuum convergence of the minimisers
  (a mesh-uniform discrete Poincare constant).
- Solvers (`drv1_a8_regress.out`). QX4's aqual.py (QX8), PSR1's psr1_field.py and HLZ1's hlz1_core.py all run Picard on
  two-point face fluxes, with mu evaluated on |grad| built from the face-normal difference plus an interpolated
  transverse component that is not differentiated.
  - R1, HLZ1 no_transverse: scaled lattice-energy gradient 1.05e-12 at its fixed point: **FAILS the frozen 1e-12 line by
    5 %.** Post-hoc (`drv1_a8_regress_posthoc.out`, not pre-registered): the residual does not fall with 200, 1000 or 5000
    Picard steps or with two Newton steps on the lattice EL (0.9e-12 to 2.0e-12); the rows' float64 round-off floor is
    2.9e-13. Reading: a round-off floor, not a mismatch; the solver's equations are L5's.
  - R2: E(u* + delta) > E(u*) for 20 random delta: PASS (a minimiser).
  - R3, HLZ1 default: scaled gradient 0.316, so its fixed point is NOT the lattice energy's critical point; |g| differs
    from the variational lattice's by up to 16 % on this coarse test grid (16 x 12 cells), reported, not graded.
  - QX17C is a 1-D spherical v3s solver with the stiffness term; not tested.
- Hygiene: DRV1/Lattice.lean (22 theorems); `lake build DRV1` passes (LEAN_NUM_THREADS=2, peak RSS 2.95 GB); 347 of
  347 theorems show only `propext`, `Classical.choice`, `Quot.sound`; no `sorry`. MUTATE (`drv1_a8_mutate.out`):
  control + M1 (no strict convexity: a non-convex profile) + M2 (no strict monotonicity): uniqueness and its user
  fail, existence and EL survive, as predicted.
- Constants unchanged: kappa = 1/2, X = 5.41, L* POSTULATE-FITTED. Adopts nothing; changes no gate word.

**Addendum A7 (Carl's decision 2026-12-10; criteria `FROZEN_CRITERIA_A7.md`, origin 3ae5a8e435): RECORD AQUAL;
SPINE PARTIAL. Form B's adopted action has an AQUAL static limit, so P1 stands and S10c-disc stays PROVED (PARTIAL)
with residual AQUAL 3-D existence. QUMOND's own (bi-potential) action is derived in 3-D (B1-B5 PROVED) as a
carrier-alternative result. Counts unchanged: 26 PROVED, 5 PROVED (PARTIAL), 2 POSTULATE, 1 POSTULATE-FITTED. The
spine is NOT COMPLETE apart from P14 / P16 and the CMB numerics boundary.**
- Record: rule 1 (CJ1 `COMPLETED_FORM.md`) names QX17's action (A); its static weak gamma_L = 0 limit is
  div[mu(|grad Phi|/a0) grad Phi] + mu_K^2 Phi = 4 pi G rho_b (QX17 RESULT; RTS1 [R28], mu from the Legendre map).
  SFR1 A3: form B's carrier is "v3s, not C5". TWA1's C5 (khronon-QUMOND) is a candidate whose NR limit is QUMOND;
  ASG1's label "C5, form B's carrier v3s + ..." conflates them. L297, PAPER72 and A83 state no static functional.
- What the scorecard's QUMOND is, then: an approximation to the action's AQUAL field. HLZ1 already bounds it where
  graded: disc grid max 0.012 dex (deepest discs); G16 K_z band edge +0.0003 / +0.0004 dex; G10a is graded on the
  exact AQUAL field (QX8). No G10 / G16 word moves on that bound.
- Convention: with + rho Phi as often printed, varying Phi gives lap psi = -4 pi G rho (psi = -Phi_N). Milgrom's
  sign - rho Phi gives psi = Phi_N; A7 uses it.
- B1 (`BP.varPhi`), B2 (`BP.varPsi`): the first variations in Phi and in psi on any bounded open U in R^(n+1),
  integrated by parts (ELV1's `first_variationK`, `ibpU`).
- B3 (`BP.statPhi_iff`, `BP.statPsi_iff`, `BP.bipotential_EL`): stationary in both <=> lap psi = 4 pi G rho and
  div(grad Phi - Q'(|grad psi|^2/a0^2) grad psi) = 0 at every point of U (Q C^1).
- B4 (`BP.qumond_EL`): with Q_eps (Q'_eps = nu(sqrt z), the record's Q', for z >= eps) on a region where
  |grad psi| >= a0 sqrt(eps): lap psi = 4 pi G rho and lap Phi = div(nu(|grad psi|/a0) grad psi): QUMOND.
- B5 (`BP.spherical_qumond`, `BP.spherical_qumond_law`): the radial Gauss form with regularity gives
  g = nu(g_N/a0) g_N and the law g^2/(a0 + g) = g_N.
- Not covered: nulls of grad psi for the record's Q (Q'(z) ~ z^(-1/4) is not continuous at 0; only Q' grad psi is).
- Hygiene: DRV1/BiPotential.lean (16 theorems); `lake build DRV1` passes (LEAN_NUM_THREADS=2, peak RSS 2.95 GB);
  325 of 325 theorems show only `propext`, `Classical.choice`, `Quot.sound`; no `sorry`. MUTATE
  (`drv1_a7_mutate.out`): control MATCH, M1 (cross term without its 2) MATCH, **M2 (source sign) MISMATCH**:
  varPsi also failed, on a proof term the twin did not edit (see DEPARTURES A7-D2); the POST-HOC twin M2b
  (`drv1_a7_mutate_posthoc.out`) fixes that one term and matches (varPsi survives). Regressions
  (`drv1_a7_regress.out`): both first variations, Q_eps' = nu(sqrt z), the law: ALL PASS.
- Constants unchanged: kappa = 1/2, X = 5.41, L* POSTULATE-FITTED. Adopts nothing; changes no gate word.

**Addendum A6 (Carl's decision 2026-12-10; criteria `FROZEN_CRITERIA_A6.md`, origin 1b9d8744f6): SPINE PARTIAL.
QUMOND's second solve is CLOSED in the weak sense for QUMOND's own field (Y1-Y5 PROVED). S10c-disc stays PROVED
(PARTIAL), because the action's own 3-D field equation is AQUAL's, not QUMOND's (correction C3). The spine is NOT
COMPLETE apart from P14 / P16 and the CMB numerics boundary: AQUAL 3-D existence remains. Counts unchanged:
26 PROVED, 5 PROVED (PARTIAL), 2 POSTULATE, 1 POSTULATE-FITTED.**
- Corrections recorded before any proof: (C1) V(g_N) is continuous at nulls; the |x - x0|^(-1/2) there is its
  divergence, which the weak form never evaluates, so no null hypothesis is needed. (C2) A4's W is singular only at
  x = 0, through the point-mass monopole; the uniform-ball monopole removes it, so A5's lemma applies unchanged and no
  L^1_loc generalization is needed. (C3) S2b: the action's 3-D equation is div(mu(abs(grad phi)/a0) grad phi) =
  4 pi G rho (AQUAL); QUMOND agrees with it only under symmetry.
- Y1 (`gN_continuous`, `qumond_field_continuous`): g_N = Kv * rho is continuous (Kv locally integrable), so the
  QUMOND source field V(g_N) is continuous on R^3: the regularity the scorecard uses.
- Y2 (`Wr_continuous`, `Wr_decay`): W' = V(g_N) - V(g_s), g_s = -G M x/max(R, abs(x))^3, is continuous with
  abs(W'(y)) <= C/(1 + abs(y))^3.
- Y3 (`PhiS_hasFDeriv`, `PhiS_contDiff`): Phi_s(x) = integral_0^abs(x) abs(V(g_s)) is C^1 with gradient -V(g_s),
  the centre included (it is not C^2 there, as A5's NO-GO requires).
- Y4 (`PhiS_weak`): integral Phi_s lap psi = integral grad psi . V(g_s).
- Y5 (`qumond_weak_solve`): P = Phi_W' - Phi_s satisfies integral P lap psi = -integral grad psi . V(g_N) for every
  psi C^3 with compact support: lap P = div V(g_N) weakly; QUMOND's potential is -P.
- Residual: 3-D existence for the action's AQUAL equation (direct method; Sobolev spaces not in Mathlib);
  densities without compact support.
- Hygiene: module DRV1/Assemble.lean (18 theorems); `lake build DRV1` passes (LEAN_NUM_THREADS=2, peak RSS
  3.09 GB); 309 of 309 theorems show only `propext`, `Classical.choice`, `Quot.sound`; no `sorry`. MUTATE
  (`drv1_a6_mutate.out`): control + M1 (point-mass monopole) + M2 (drop the centre of mass), each fails exactly its
  predicted theorems. Regressions (`drv1_a6_regress.out`): g_N = g_s for a uniform ball, Phi_s' = abs(V(g_s)),
  Phi_s - Phi0 constant outside R, abs(V(g_s)) ~ r^(1/2) at the centre: ALL PASS.
- Constants unchanged: kappa = 1/2, X = 5.41, L* POSTULATE-FITTED. Adopts nothing; changes no gate word.

**Addendum A5 (Carl's decision 2026-12-10; criteria `FROZEN_CRITERIA_A5.md`, origin 3960557cbb): SPINE PARTIAL.
The second solve is CLOSED in the weak sense for every continuous W = O(abs(x)^-3) (Z3, Z4), and a classical C^2
second solve is shown NOT to exist (Z1). S10c-disc stays PROVED (PARTIAL): the QUMOND assembly needs a smooth
monopole, because A4's W is singular at x = 0. Counts unchanged: 26 PROVED, 5 PROVED (PARTIAL), 2 POSTULATE,
1 POSTULATE-FITTED.**
- Corrections recorded before any proof: (C1) decay was not the obstruction. W = O(abs(x)^-3) gives an absolutely
  convergent vector-form potential, and even a scalar source O(r^-3) has a convergent Newton potential; the log
  divergence at r^-3 is the total charge, which sets the potential's decay rate, not its existence. Neither the
  sharpened r^-4 bound nor the conditional (zero-monopole) limit is needed for existence. (C2) The point-mass split
  is singular at x = 0. (C3) For rho >= 0 with M > 0, g_N always has a null (the minimum of u), where V grows like
  sqrt(a0 abs(x - x0)).
- Z1 (`null_no_go`): at the isotropic null g_N = -c x, no potential that is C^2 at the null has gradient -V(g_N)
  at every other point. So the second solve is read weakly.
- Z2 (`newtonPot_zero_monopole`): zero total mass gives abs(x) u(x) -> 0 (with mass M the limit is -G M).
- Z3 (`phiW_integrable`): Phi_W(x) = (1/4 pi) integral W(y).(x - y)/abs(x - y)^3 dy converges absolutely at every
  x for W continuous with abs(W(y)) <= C/(1 + abs(y))^3.
- Z4 (`grad_kernel_identity`, `phiW_weak`): integral Phi_W lap psi = -integral W . grad psi for every psi C^3 with
  compact support. The route: K * lap psi = -4 pi psi (A3), differentiated along v; integration by parts against
  the regularized kernel; eps -> 0 by dominated convergence with the dominator abs(v) abs(t)^-2 abs(lap psi);
  then Fubini, with the product integrability from the convolution-integrand lemma.
- Z5 (`gN_ne_zero_far`): g_N != 0 for abs(x) >= 2R and abs(x)^2 > 603 abs(G) (int abs(rho)) R^2/(G M).
- Residual: the QUMOND assembly (A4's W = V(g_N) - V(g_pm) is singular at x = 0; a smooth monopole V(g_s) =
  -grad Phi_s and the continuity of g_N are not formalized), AQUAL existence, densities without compact support.
- Hygiene: module DRV1/Solve2.lean (12 theorems); `lake build DRV1` passes (LEAN_NUM_THREADS=2, peak RSS 3.14 GB);
  291 of 291 theorems show only `propext`, `Classical.choice`, `Quot.sound`; no `sorry`. MUTATE
  (`drv1_a5_mutate.out`): control + M1 (nonzero monopole in Z2) + M2 (the linear field in Z1), each fails exactly
  its predicted theorem. Regressions (`drv1_a5_regress.out`): f(t)/t ~ t^(-1/2) at the null; zero- versus
  nonzero-mass decay; Phi_W from its integral equals the known potential for a radial W to 1e-8: ALL PASS.
- Constants unchanged: kappa = 1/2, X = 5.41, L* POSTULATE-FITTED. Adopts nothing; changes no gate word.

**Addendum A4 (Carl's decision 2026-12-10; criteria `FROZEN_CRITERIA_A4.md`, origin d68da9d1c2): SPINE PARTIAL.
QUMOND's second solve is split without Riesz transforms into an exact monopole and a remainder that decays like
abs(x)^-3 (Q1-Q5 PROVED); the remainder's potential is not yet constructed (residuals R1, R2, R3, R4 open), so
S10c-disc stays PROVED (PARTIAL). Counts unchanged: 26 PROVED, 5 PROVED (PARTIAL), 2 POSTULATE, 1 POSTULATE-FITTED.**
- Q1 (`monopole_gradient`, `Phi0_log_growth`): V(g_pm) = -grad Phi0(abs(x)) exactly for x != 0, with
  Phi0(r) = -sqrt(A)/r - sqrt(A + B r^2)/r + sqrt(B) arsinh(r sqrt(B/A)), A = (GM)^2/4, B = a0 G M; its slope is
  nu(GM/(a0 r^2)) GM/r^2, and Phi0(r) - sqrt(a0 G M) log r tends to -sqrt(B) + sqrt(B) log(2 sqrt(B/A)).
- Q2 (`phantomV_lip`): abs(V(g) - V(h)) <= (1 + 2 sqrt(a0/abs(g))) abs(g - h) for g != 0, any h (the frozen
  constant).
- Q3 (`kernel_bound`, `gN_multipole`): rho continuous, supported in the R-ball, centre of mass 0:
  abs(g_N(x) - g_pm(x)) <= 603 abs(G) (integral abs(rho)) R^2/abs(x)^4 for abs(x) >= 2R (second-order kernel
  remainder, explicit constant; the dipole term integrates to zero).
- Q4 (`phantom_remainder_decay`): abs(W(x)) <= E/abs(x)^4 + 2 sqrt(a0/(GM)) E/abs(x)^3, E = 603 abs(G)
  (integral abs(rho)) R^2: W = O(abs(x)^-3).
- Q5 (`growth_class_unique`): two C^2 potentials with equal lap3 and a decaying difference are equal.
- Residual (named in the criteria before any proof): R1 div W = O(abs(x)^-4); R2 a Newton-potential theorem for
  the C^1, non-compactly-supported source div W (A3's needs C^2 compact support), so Phi_W's existence is open;
  R3 interior field nulls (V Holder-1/2 there); R4 g_N = -grad u (A3's potential) outside the support.
- Hygiene: module DRV1/Split.lean (16 theorems); `lake build DRV1` passes (LEAN_NUM_THREADS=2, peak RSS 3.18 GB);
  279 of 279 theorems show only `propext`, `Classical.choice`, `Quot.sound`; no `sorry`. MUTATE
  (`drv1_a4_mutate.out`): control + M1 (drop the monopole split: bound V(g_N) alone) + M2 (drop the centre of
  mass), each fails exactly its predicted theorems. Regressions (`drv1_a4_regress.out`): Phi0's slope, the log
  limit, the Lipschitz bound (max ratio 0.98), the kernel constant (observed max 7.6 vs 603), and the r^-4 / r^-3
  orders for two point masses: ALL PASS.
- Constants unchanged: kappa = 1/2, X = 5.41, L* POSTULATE-FITTED. Adopts nothing; changes no gate word.

**Addendum A3 (Carl's decision 2026-12-10; criteria `FROZEN_CRITERIA_A3.md`, origin 562d0d9347): SPINE PARTIAL.
QUMOND's first solve is PROVED on all of R^3; S10c-disc stays PROVED (PARTIAL) with its residual narrowed to the
second solve. Counts unchanged: 26 PROVED, 5 PROVED (PARTIAL), 2 POSTULATE, 1 POSTULATE-FITTED.**
- N1-N9: for rho C^2 with compact support, u = -G (1/abs(x)) * rho is C^2 and lap u = 4 pi G rho at every point of
  R^3 (`Newton.newton_poisson`). Route: 1/abs(x) locally integrable; Mathlib's convolution calculus moves both
  derivatives onto rho; the regularized kernel (abs(x)^2 + eps^2)^(-1/2) has Laplacian -3 eps^2 (abs(x)^2 +
  eps^2)^(-5/2), whose mass is 4 pi (polar integration, ball volume 4 pi/3); integration by parts twice per axis; the
  approximate identity (scaling + dominated convergence); and eps -> 0 (dominated convergence) give
  integral (1/abs(t)) lap psi = -4 pi psi(0).
- N10: a C^2 function with lap = 0 that tends to 0 at infinity vanishes (weak maximum principle with
  h + delta abs(x - x0)^2 and the one-variable second-derivative test); the potential decays
  (`newtonPot_decay`), so it is the unique decaying C^2 solution (`poisson_unique_decaying`).
- N11: the phantom source V = nu(abs(g_N)/a0) g_N (0 at g_N = 0) is continuous on R^3, abs(V) = abs(g_N)/2 +
  sqrt(abs(g_N)^2/4 + a0 abs(g_N)) <= abs(g_N) + sqrt(a0 abs(g_N)), and abs(V) <= C/r^2 + sqrt(a0 C)/r when
  abs(g_N) <= C/r^2. What the second solve needs, and Mathlib lacks: V is not compactly supported (only O(1/r)) and is
  Holder-1/2 at field nulls, so Lap phi = div V on R^3 needs the Helmholtz projection (Riesz transforms on L^p,
  p > 3) or a weighted-space solve.
- Hygiene: module DRV1/Newton.lean (46 theorems); `lake build DRV1` passes (LEAN_NUM_THREADS=2, peak RSS 3.14 GB);
  263 of 263 theorems show only `propext`, `Classical.choice`, `Quot.sound`; no `sorry`. MUTATE
  (`drv1_a3_mutate.out`): control + 2 twins (N4 coefficient 3 -> 2; N5 mass 4 pi -> 3 pi), each fails exactly its
  predicted 5 theorems. Regressions (`drv1_a3_regress.out`): sympy Laplacian, mpmath mass, Poisson for a radial bump
  inside and outside, far-field r u -> -G M: ALL PASS.
- Constants unchanged: kappa = 1/2, X = 5.41, L* POSTULATE-FITTED. Adopts nothing; changes no gate word.

**Addendum A2 (Carl's decision 2026-12-10; criteria `FROZEN_CRITERIA_A2.md`, origin fedeb9a3b6): SPINE PARTIAL.
Rows S12b and S16 close as exact postulates; the five PROVED (PARTIAL) rows S2b, S10c-disc, S12d, S13d, S14b block
SPINE COMPLETE, each on a named Mathlib gap or compiled numerics.**
- **Counts: 34 rows; 26 PROVED, 5 PROVED (PARTIAL), 2 POSTULATE (physics not derived by the action: S12b = P14,
  S16 = P16), 1 POSTULATE-FITTED (S17, L*), 0 COMPLETE-WITH-NUMERICS, 0 NOT FORMALIZED.** (Before A2: 28 / 5 / 0 / 1 /
  0. S12b and S16 were counted PROVED for their algebra while their physics content was NOT FORMALIZED; they now carry
  the word the criteria give them.)
- (iv) S12d: the PN field equations are derived from the static density in Lean (`PNDerive`): K_ij = 0 on static
  slices; the Christoffel symbols of e^(2 zeta) delta from the metric; R3 = -e^(-2 zeta)(4 lap zeta + 2 abs(grad
  zeta)^2) as the trace of the Ricci tensor built from them; N sqrt(gamma)(R3 + alpha_c a^2) = KM3's density; radial
  jets; integration by parts to L1 = r^2 e^(n+zeta)[4 n' zeta' + 2 zeta'^2 + alpha_c n'^2]; its Euler-Lagrange
  expressions with the flux derivatives computed in Lean; on KM3's ansatz no O(1), O(e) term and O(e^2) =
  (m^2/r^2) eqN, eqZ, so beta = 1 (`beta_from_action`) rests on derived equations. Still PARTIAL: the ADM split and
  dust coupling are taken as the action's form; ELV1's proved first variation covers k L(psi') + j psi only, so the
  Euler-Lagrange expression of this nonlinear radial Lagrangian is used as the stationarity condition.
- (vi) S14b: KM1's system is the Euler-Lagrange system of a symmetric quadratic form; eliminating the constraints
  gives A omega^2 - B k^2 with A = (8 + 12 eps)/eps, B = 4 (2 - alpha)/alpha: no ghost and no gradient instability
  for eps > 0, 0 < alpha < 2, c_s^2 = eps (2 - alpha)/(alpha (2 + 3 eps)), the zero of KM1's determinant; a ghost
  for -2/3 < eps < 0. H2N5's G8b chain (multi-cell C1/C2 and the bounded-operator continuum chain) now compiles on
  the spine with targeted imports (`DRV1.G8b`). Still PARTIAL: continuum hypotheses H-W, H-R, H-T.
- (ii) S10c-disc: not advanced. Mathlib has no Newtonian potential on R^n and no mean-value property or Liouville
  theorem for harmonic functions on R^n (complex plane only); a self-contained proof did not fit the lane.
- (vii), (viii): P14 and P16 are exact Lean structures (`P14Screen`, `P16Joint`); proved from them: Newton inside L*,
  the law outside, 0 <= g - g_N <= a0 outside, the step at L*; the join at R_3, continuity and monotonicity of the
  slow profile, total X M_b on both branches, lensing mass M + M_ph = nu M inside R_3, v* falling with H.
- (v) S13d: the truncated cold hierarchy (any l_max) at v = 0 freezes every l >= 2 moment and reduces l = 0, 1 to
  CDM exactly (`Hierarchy`). COMPLETE-WITH-NUMERICS not awarded: the CO1 run used compiled CLASS.
- (iii) S9: PROVED in the FRW scope, which is the whole of its use (a0 enters only on FRW). General-spacetime Bianchi
  not claimed (no Riemann tensor of a general metric in Mathlib).
- ELV1 patch 3 (origin 0ba55c950a) applied: S2b now covers any bounded open region, field nulls included; still
  PROVED (PARTIAL) (phi C^2 on R^3, bounded U, existence).
- Hygiene: 5 new modules (PNDerive, Scalar, G8bChain, Rules, Hierarchy); `lake build DRV1` passes with
  LEAN_NUM_THREADS=2, peak RSS 3.03 GB; `#print axioms` 217 of 217 DRV1 theorems and 38 of 38 cross-library (ELV1)
  constants show only `propext`, `Classical.choice`, `Quot.sound`; no `sorry`, `native_decide` or `axiom`. MUTATE
  (`drv1_a2_mutate.out`): 5 controls and 7 twins, every twin fails exactly its predicted set. Regressions
  (`drv1_a2_regress.out`): 20 symbolic checks, ALL PASS (exact zeros), incl. an independent sympy Ricci scalar of
  the conformal 3-metric and KM1's determinant.
- Constants unchanged: kappa = 1/2, X = 5.41, L* POSTULATE-FITTED. Adopts nothing; changes no gate word.

**ELV2 patch (lane ELV2; `../ELV2_3d_uniqueness/ELV2_SPINE_PATCH.md`), applied: uniqueness of the 3-D field equation
on boxes is PROVED. The spine stays PARTIAL; the counts do not change.**
- Form B's flux v -> mu(abs(v)/a0) v is strictly monotone (`ELV2.JB_strictMono`). By the monotone-operator argument,
  the AQUAL / form B equation div(mu(abs(grad phi)/a0) grad phi) = 4 pi G rho with Dirichlet data has at most one C^1
  solution on a box, weak or strong (`ELV2.formB_weak_unique`, `ELV2.formB_strong_unique`); so does the linear
  Poisson problem, i.e. the Newtonian potential and QUMOND's second step (`ELV2.poisson_unique`). Two stationary points
  of the action (ELV1 A1) with equal boundary values coincide (`ELV2.stationary_unique`).
- Row S10c-disc stays PROVED (PARTIAL); its residual narrows to existence (no Sobolev spaces in Mathlib),
  uniqueness on all of R^3 with a condition at infinity and on non-box regions, and the Helmholtz identification.
- Counts unchanged: 34 rows; **28 PROVED, 5 PROVED (PARTIAL), 0 POSTULATE, 1 POSTULATE-FITTED (L*), 0 NOT
  FORMALIZED.** `lake build ELV2` passes; 38 of 38 ELV2 theorems show only `propext`, `Classical.choice`,
  `Quot.sound`; MUTATE all as predicted. Constants unchanged: kappa = 1/2, X = 5.41, L* POSTULATE-FITTED. Adopts
  nothing; changes no gate word.

**ELV1 patch 2 (ELV1 addendum A1, origin 8b769849bc; `ELV1_SPINE_PATCH_2.md`), applied: S2b now covers the 3-D field
equation and is PROVED (PARTIAL). The spine stays PARTIAL.**
- On any box in R^3, form B's static functional is stationary iff div(mu(abs(grad phi)/a0) grad phi) = 4 pi G rho at
  every interior point, wherever grad phi != 0 (`ELV1.D3.formB_stationary3_iff`). The spherical equation is its
  radial case (`ELV1.D3.spherical_consistency`).
- S2b's word is PROVED (PARTIAL: boxes only, from Mathlib's divergence theorem; field nulls grad phi = 0 not
  covered). Gap (ii)'s variational part is closed: the disc field equation is the action's. Solving it for a general
  disc stays the residual (S10c-disc; numerics).
- Counts now: 34 rows; **28 PROVED, 5 PROVED (PARTIAL), 0 POSTULATE, 1 POSTULATE-FITTED (L*), 0 NOT FORMALIZED.**
  S2b moves from PROVED (spherical scope) to PROVED (PARTIAL) because its row now carries the 3-D claim and its
  residual. P2 is needed as a postulate only at field nulls or on general domains.
- `#print axioms` on all cited ELV1 constants (now 28, with the 7 `ELV1.D3` theorems) and 4 DRV1 companions: 32 of
  32 clean (`drv1_elv1_axioms.out`).
- Constants unchanged: kappa = 1/2, X = 5.41, L* POSTULATE-FITTED. Adopts nothing; changes no gate word.

**ELV1 patch 1 (before patch 2):**

**ELV1 patch (lane ELV1, origin 1bdff3083a; `ELV1_SPINE_PATCH.md`), applied: S2b and S9's Bianchi step are PROVED in
their scope. The spine stays PARTIAL.**
- **S2b: POSTULATE -> PROVED (spherical).** Form B's radial action is stationary iff DRV1's P-EL holds
  (`ELV1.radial_stationary_iff`, `ELV1.EL_of_stationary`); the law follows from stationarity with no P-EL premise
  (`ELV1.law_of_stationary`). P2 drops out of the postulate list in spherical symmetry. The **3-D variation stays
  OPEN** (gap (ii)).
- **S9: Bianchi step PROVED (flat FRW).** Christoffel symbols, covariant divergence and the contracted Bianchi
  identity are computed from the FRW metric (`ELV1.FRW.bianchi_frw`); p = -rho gives rho_Lambda and a0 constant, and
  w != -1 gives both varying. P8 is replaced by the weaker P8' (no energy exchange of the Lambda sector). The
  general-spacetime identity is not claimed.
- Counts now: 34 rows; **29 PROVED, 4 PROVED (PARTIAL), 0 POSTULATE, 1 POSTULATE-FITTED (L*), 0 NOT FORMALIZED.**
  Postulates in the spherical / FRW scope: 15 (P1, P3-P7, P8', P9-P16) plus 4 data inputs; P2 remains a postulate
  only for non-spherical systems.
- The ELV1 theorems are referenced by name from the `ELV1` library, not copied. `#print axioms` on the 21 cited ELV1
  constants and 4 DRV1 companions: 25 of 25 show only `propext`, `Classical.choice`, `Quot.sound`
  (`drv1_elv1_axioms.out`). `lake build ELV1` passes (peak RSS 0.75 GB).
- Still open: the 3-D variation and disc existence (ii), the residuals of S12d, S13d, S14b, rule 6 (vii) and the
  screen's covariant key (viii). Constants unchanged: kappa = 1/2, X = 5.41, L* POSTULATE-FITTED. Adopts nothing;
  changes no gate word.

**Addendum A1 (before the ELV1 patch):**

**Addendum A1 (Carl's decision 2026-12-10; criteria `FROZEN_CRITERIA_A1.md`, origin eb88293e48): the four steps the
record did numerically are now PROVED (PARTIAL). The spine stays PARTIAL.**
- **S14b khronon / light-cone health: PROVED (PARTIAL).** G8a's kinetic matrix, sigma elimination and Minkowski tensor
  (omega^2 = k^2); criterion B's ordering; criterion A's FAILS content; G8b's chain in its one-cell case. Residual:
  G8b's multi-cell chain (H2N5, cited) and its continuum hypotheses H-W, H-R, H-T; C5's Minkowski scalar and non-FRW
  numerics.
- **S12d PPN: PROVED (PARTIAL).** The static linear solution is unique: gamma = 1, G_N = G/(1 - alpha_c/2). KM3's
  O(m^2/r^2) equations give beta = 1 (control gamma = 2 gives 3/2). BPS alpha_2 differs from the FJ form at
  O(alpha_c^2). Nordtvedt, Mercury, and the screen adds 0. Residual: the PN field equations' derivation from the
  action (KM3 sympy; Mathlib has no Lorentzian curvature calculus).
- **S10c-disc non-spherical field: PROVED (PARTIAL).** Slab and infinite cylinder: QUMOND's solution is the algebraic
  law exactly (the slab is G16's vertical field). The 3-D phantom identity and the exact sign condition for a
  negative disc phantom. QUMOND as an L^2 projection: norm(g) <= norm(nu g_N). Residual: 3-D existence / uniqueness for
  a general disc and the Helmholtz identification (no Poisson theory or Helmholtz-Hodge on R^3 in Mathlib).
- **S13d CMB perturbations: PROVED (PARTIAL).** The fluid equations reduce exactly to CDM's at w = c_s^2 = eps = 0;
  pressure term <= 1e-9 k^2 abs(delta); Y-gating kills the linear coupling; Poisson source rho_b (delta_b + X delta_c);
  EdS modes t^(2/3), t^(-1). Residual: the Boltzmann hierarchy, recombination and line of sight (CLASS numerics) and
  X's fit.
- Counts now: 34 rows; 28 PROVED, 4 PROVED (PARTIAL), 1 POSTULATE, 1 POSTULATE-FITTED, 0 NOT FORMALIZED. 125 written
  theorems; `#print axioms` 162 of 162 clean.
- Hygiene: clean rebuild 62.1 s, peak RSS 2.63 GB; regressions ALL PASS. **MUTATE: 3 of the 4 step twins match their
  frozen prediction; S14b's twin is a MISMATCH by one extra theorem** (`KQ_taylor`, A1-D1), and the 4 controls fail
  none.
- Constants unchanged: kappa = 1/2, X = 5.41, L* POSTULATE-FITTED. A1 adopts nothing and changes no gate word.

**The verdict (DRV1, before A1):**
- Form B's formula chain now rests on one machine-checked spine. It runs from 16 named postulates and 4 data inputs
  to every quantitative formula the scorecard uses.
- Of the spine's 33 steps, Lean proves 28, with 91 theorems over Mathlib's reals. One step is a postulate, one is a
  fitted postulate, and three are not formalized.
- The law itself is derived, not assumed: from the action's F, in spherical symmetry, nu(y) = 1/2 + sqrt(1/4 + 1/y).
- The spine is **PARTIAL**. Eight gaps keep it from complete (`SPINE.md` section 2):
  - two formal steps Mathlib cannot yet state: the Euler-Lagrange variation and the Bianchi tensor step;
  - four that the record does numerically: the non-spherical (disc) field equation, PPN gamma and beta at
    post-Newtonian order, the CMB perturbations, and the khronon / light-cone health;
  - two that are not derivable on the record: rule 6 (R_3, the joint) and the screen's covariant key.
- Every constant stays **POSTULATE-FITTED**: kappa = 1/2, X = 5.41, L*. DRV1 derives none of them and tried no new
  route.

Criteria: `FROZEN_CRITERIA.md`, committed alone first (origin ad4a23c102). Departures D1-D8 are in `DEPARTURES.md`.
Carl's decision (2026-12-10) opened the lane. Information only: adopts nothing, changes no gate word. kappa = 1/2 and
5.41 FITTED. Footings never pooled. Cold dark energy is a gravitating field component.

## 1. The counts (after addendum A1; DRV1's own counts in brackets)

| | number |
|---|---|
| spine steps (rows of `SPINE.md` section 1) | 34 [33]: A1 added row S10c-disc |
| PROVED | 28 after ELV1 patch 2 [29 after patch 1 (S2b, spherical); 28 in DRV1]. Three carry a named NOT FORMALIZED part: S9 (the Bianchi identity on a general spacetime; on flat FRW it is proved by ELV1), S12b (the screen's key), S16 (R_3); S10c's disc part is now row S10c-disc |
| PROVED (PARTIAL) | 5 after ELV1 patch 2 [4 after A1; 0 in DRV1]: S2b (boxes, grad phi != 0), S10c-disc, S12d, S13d, S14b, each with its residual in `SPINE.md` |
| POSTULATE | 0 after the ELV1 patch [1: S2b, the Euler-Lagrange equation P2, now PROVED in spherical symmetry] |
| POSTULATE-FITTED | 1 (S17, L*) |
| NOT FORMALIZED | 0 [3] |
| Lean theorems written | 125 [91] in 12 [8] modules plus the root, plus 34 postulate fields |
| `#print axioms` | 162 of 162 [127] lines clean: 160 show only `propext`, `Classical.choice`, `Quot.sound`; 2 `sizeOf_spec` lines show none |
| `sorry` / `native_decide` / float `#eval` / physics `axiom` | 0 / 0 / 0 / 0 |

Which postulates the proved steps rest on (the full table is in `SPINE.md`):

| postulate | proved steps that use it |
|---|---|
| P1 action F | S2a, S3-S7, S10, S11a, S12a, S14a |
| P2 Euler-Lagrange, P3 matter, P4 regularity | S2c, S4 (law), and through S4: S5-S7, S10, S11a, S12a. P2 is a theorem in spherical symmetry (ELV1); it is needed as a postulate only for non-spherical systems |
| P5 tie, P7 footing | S7 (zero point), S8 |
| **P6 kappa (FITTED)** | **only** S8b, S8c, S8d (the values a0 = c H0/5.789 and sqrt(Omega_L) times it, and c^2 sqrt(Lambda/32 pi)). The law, BTFR, phantom, lensing, Solar-System and FRW theorems hold for any kappa. The MUTATE twin confirms this. |
| P8 Lambda | S9; on flat FRW P8 is a theorem from P8' (ELV1) |
| P9 charge, P10 Friedmann | S13a, S13c |
| **P11 X (FITTED)** | S13c (Omega_m = (1 + X) Omega_b), S15 (baryon fraction 100/641) |
| P12 no slip, lensing | S11a, G3, G5 |
| P13 aether formulas | S12c (alpha1, alpha2, c_T) |
| **P14 L* (FITTED)** | S12b, S17 (G1, G2, G6, G15) |
| P15 rule 5, P16 rule 6 | S15; S16 (v* algebra only) |

## 2. What is now proved that the record had as a premise

- **The law.** ChainCert started from a declared kernel (and, in `ChainCert.Action`, from a general AQUAL mu).
  - DRV1 starts from form B's own F(s) = s - 2 sqrt s + 2 log(1 + sqrt s).
  - It proves F'(x^2) = x/(1 + x) and that x mu(x) is strictly increasing, continuous and onto.
  - It proves the spherical Gauss step and the inversion to g = nu(g_N/a0) g_N, i.e. g^2/(a0 + g) = g_N (rule 4).
  - So **nu is derived from the action in spherical symmetry**; the action's F is postulated.
- **The limits.** 1 <= nu(y) <= 1 + 1/y. nu(y) sqrt y = sqrt y/2 + sqrt(y/4 + 1) -> 1. The BTFR (r g)^2 -> G M a0
  holds on either footing.
- **The scale.** Units fix the tie's exponents. With kappa = 1/2:
  - alt: a0 = c H0 / (2 sqrt(8 pi/3)), with 5.7888 < 2 sqrt(8 pi/3) < 5.7889, proved from Mathlib's pi bounds;
  - canonical: the same times sqrt(Omega_L);
  - Lambda form: a0 = c^2 sqrt(Lambda/32 pi).
  - The two footings' ratio is sqrt(Omega_L) for every kappa > 0. kappa is a0/(c sqrt(G rho)) and nothing fixes it.
- **The phantom.**
  - Mass: (nu - 1) M = M (sqrt(1/4 + 1/y) - 1/2) >= 0.
  - Density, in spherical symmetry: rho_ph = rho ((y nu)' - 1) + a0 y (nu - (y nu)') / (2 pi G r). It is **never
    negative where rho >= 0**, because (y nu)' > 1 and nu > (y nu)' (new on the record).
- **Lensing.** With no slip, the lensing acceleration is the law's g and the lensing mass is M + M_ph. A conformal
  factor cancels from Phi + Psi at linear order, and a conformal rescaling keeps the null cone exactly (MUT2 erratum
  E1).
- **Solar System and aether.** The law exceeds Newton by at most a0 (relative a0/g_N). The screen is exactly Newton
  inside L*. Under the clock's map: alpha1 = -4 c14, alpha2 = 0 iff c2 (1 - 2 c14) = c14, and c13 = 0 so c_T = c.
- **Background.** A conserved current dilutes as a^-3. With the share, H^2/H0^2 = (1 + X) Omega_b a^-3 + Omega_L.
  Counted once gives a baryon fraction of 1/(1 + X) = 100/641.
- **Health of the static law:**
  - F' > 0: no ghost;
  - (x mu)' = x(2 + x)/(1 + x)^2 > 0: elliptic;
  - (y nu)' > 1: QUMOND well-posed.
- **Consistency.** A point mass whose g is the law satisfies the Euler-Lagrange premise, Gauss and regularity
  exactly. De Sitter satisfies the background premises. So the postulate set is not vacuous.

## 3. Hygiene

After A1:
- `lake build DRV1`: clean rebuild of all 12 modules 62.1 s, peak RSS 2.63 GB (`drv1_build.out`). The axiom audit
  peaks at 2.54 GB.
- **A1 MUTATE** (`drv1_a1_mutate.py` -> `drv1_a1_mutate.out`, Lean outputs `drv1_a1_mutate_*_lean.out`). A theorem
  fails if Lean reports an error inside it or if it compiles only through a failed theorem (`sorryAx`; A1-D2).
  - Controls (each A1 module renamed only): none fail. MATCH x 4.
  - S12d gamma = 2: fails exactly `beta_one`, `beta_value`. MATCH.
  - S10c slab boundary condition dropped: fails exactly `slab_exact`. MATCH.
  - S13d c_s^2 = 1/3: fails exactly `cdm_reduction`. MATCH.
  - S14b K(Q) sign flipped: fails `KQ2_nonneg`, `kin_entries`, `sigma_eliminated` as predicted, **and also
    `KQ_taylor`**. MISMATCH. The twin flips K(Q) and K'' but `KQ_taylor` writes K'(Q) = 2 mu^2 (Q - 1) as a literal,
    which the flip makes wrong (A1-D1). The script exits 1 and the mismatch stands as the result.
- **A1 regression** (`drv1_a1_regress.py` -> `drv1_a1_regress.out`): ALL PASS at 1e-12 (GTL3, KM3, FJ-BPS, slab,
  cylinder, EdS). CO1's omega_d/omega_b is 5.407 (canonical) and 5.412 (alt) against X = 5.41: information only.

DRV1 before A1:

- `lake build DRV1` passes. Clean rebuild 37.6 s, peak RSS 2.50 GB (`drv1_build.out`).
- Axiom audit: `drv1_axioms.out`, generated from the environment by `DRV1_Axioms.lean`.
- **MUTATE** (`drv1_mutate.py` -> `drv1_mutate.out`, Lean outputs `drv1_mutate_{K0,K,X}_lean.out`):
  - **kappa = 1/3** fails exactly `a0_alt_value`, `a0_canonical_value`, `a0_lambda_value` and the witness
    `consistent`. The other 14 top theorems still check.
  - **X = 6** fails exactly `hot_baryon_fraction` and `consistent`.
  - The **K0 control** (nothing changed) fails none.
  - All three sets equal the predictions written before the run.
- **Regression** (`drv1_regress.py` -> `drv1_regress.out`): ALL PASS at relative tolerance 1e-12.
  - The law as written in QX8, PD1, LAW2, ASG1, LCU1 and RTG10 matches nu and its closed forms on y in
    [1e-8, 1e8], on both footings.
  - PD1's phantom mass matches on y in [1e-8, 1e3]. Above that, PD1's float cancellation costs up to 4.8e-9; this is
    information, D3.
  - a0kit's footings and Z match to <= 4.4e-16.
  - PD1's committed footings imply H0 = 67.40 km/s/Mpc and Omega_L = 0.6847.

## 4. The existing Lean certificates, classified

`drv1_cert_inventory.py` -> `.tsv`, `.out`. It is a syntactic classifier; its rules are in the script. It covers 363
`.lean` files in `fable_independent_2026/lean_2026`:

| class | files |
|---|---|
| REAL-PROOF (general statements only) | 132 |
| MIXED (general plus closed numeric statements) | 118 |
| MUTATE twins | 91 |
| NO-THEOREMS | 14 |
| NUMERIC-ONLY (spot checks) | 4 |
| UNSOUND-FLAG (`sorry` in 4 probe or skeleton files) | 4 |

- Theorem statements: 2,895 general and 617 closed (numeric spot checks).
- `native_decide`: 0. `#eval`: 0. Physics `axiom` declarations: 0.
- Every file DRV1 re-proves is REAL-PROOF or MIXED, and its general theorems are real proofs:
  - REAL-PROOF: ChainCert Gauss and Chain; L279, L280, QX17B.
  - MIXED: ChainCert Action, Certificates and Footing; L297.
- The closed statements in MIXED files are numeric spot checks (for example L297's 1e-10 <= 1e-9). DRV1 uses none
  of them as a physics step.

## 5. Per constant

| constant | word | basis |
|---|---|---|
| kappa = 1/2 | **POSTULATE-FITTED** | `Scale.kappa_of_a0` shows the chain leaves kappa free. MUTATE K shows only the three value theorems depend on it. No route on record (HFX1, ATT1, CHQ1, TSK1, the horizon routes, the walled SM bridge) derives it, and DRV1 tried none, so no null was needed. |
| X = 5.41 | **POSTULATE-FITTED** | It enters through P10/P15 only. It is fitted to the CMB. |
| L* (about 25 pc; 0.06 pc for MUT1's member) | **POSTULATE-FITTED** | It enters through P14 only. HFX1: numerology-level, not forced. |

## 6. Files

- Lean: `fable_independent_2026/lean_2026/DRV1.lean`, `DRV1/{Law,Field,Scale,Phantom,Lensing,Solar,Cosmo,Spine}.lean`,
  A1: `DRV1/{Health,PPN,Disc,Perturb}.lean`; `DRV1_Axioms.lean`.
- `lakefile.toml`: one added `[[lean_lib]] name = "DRV1"` block. No other line changed; `defaultTargets` unchanged.
- Lane: `FROZEN_CRITERIA.md`, `SPINE.md`, `POSTULATES.md`, `DEPARTURES.md`, `RESULT.md`, `drv1_build.out`,
  `drv1_axioms.out`, `drv1_mutate.py`/`.out` (+ three Lean outputs), `drv1_regress.py`/`.out`,
  `drv1_cert_inventory.py`/`.tsv`/`.out`.
- A1: `FROZEN_CRITERIA_A1.md`, `drv1_a1_mutate.py`/`.out` (+ eight Lean outputs), `drv1_a1_regress.py`/`.out`.
- ELV1 patch: `fable_independent_2026/lean_2026/DRV1_ELV1_Axioms.lean` (imports DRV1 and ELV1) -> `drv1_elv1_axioms.out`.
