# QW5_FORMATION_NORM — REPORT: the formation-set normalisation is transport, and it selects no amount

**Word: FREE (proof) for Q-A (the amount / the share): the record's action and
the formation dynamics now available conserve the brought charge exactly and
select no amplitude; 5.41 stays FITTED. Beside it, Q-B (L*):
DERIVED-DIFFERENT (numbers) — the only formation-internal length candidates give
0.005943 pc canonical / 0.005031 pc alt (the fold-curing sound-speed length) and
0.59812 / 0.49488 pc (the fold closing-speed length), none matching the fitted
25 pc and all below the record's G6 floor — so L* also stays FITTED. A5 beside:
even perfect delivery of the whole cosmic share cannot reach the rule-6 target at
R_3 (0.603236 / 0.546476 < 1).**

Lane `qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_NORM`, wave 2026-12-12.
Criteria `FROZEN_CRITERIA.md` committed ALONE first (3f1c202104), before any
script, number, Lean file or capture existed in this folder. Information only;
adopts nothing; changes no gate word. kappa = 1/2, the share 5.41 and L* are
FITTED. Footings canonical (a0 = 9.3603e-11 m/s^2) and alt (a0 = 1.1312e-10
m/s^2) computed, reported and compared SEPARATELY; never pooled. No network; no
fabricated number. Every number below is produced by `norm_derive.py`
(capture `norm_derive.out`), read from a committed record file named inline, or
read from this lane's `QW5_FORMATION_NORM_results.json`. Environment: python
3.13.9, numpy 1.26.4, scipy 1.14.1, sympy 1.13.1; peak RSS 108.4 MB; wall 0.9 s
(derivation run). Lean: 6 theorems, standard axioms, zero sorry, BUILD OK, peak
child RSS 5762.7 MiB (captures `norm_build.out`, `norm_axioms.out`,
`norm_twins_lean.out`).

## 0. The verdict, against the frozen outcome table

| question | word | what was measured |
|---|---|---|
| Q-A — the amount / the share 5.41 | **FREE (proof)** | the delivered charge per unit comoving volume equals the brought one EXACTLY (sympy residual 0; Lean ledger theorem; published ledger residual 9.49e-15 / 2.4e-14); the stationary split family admits every amplitude tried (4/4 at the solver tolerance per footing; a 1-16x ladder 4/4 at the frozen absolute gate); no formation-internal candidate matches 5.41 (A3 0.142067/0.142184 of the share; A4 100/50; A5 0.603236/0.546476). 5.41 stays FITTED. |
| Q-B — L* | **DERIVED-DIFFERENT (numbers)** | B2 = c_s2_crit r_M = 0.005943253 / 0.005030830 pc (2.377e-4 / 2.012e-4 of 25 pc; 3648x / 4542x below the G6 floor); B3 = dV^2 r_M = 0.598122 / 0.494884 pc; B1 = 1/mu = 5050.505 pc; B4 = r_M = 9151.914 / 8325.054 pc. None matches 25 pc; L* stays FITTED. |
| lane word | **FREE (proof)** | = the Q-A word; Q-B reported beside |
| beside (A5) | **NO-GO for 5.41 as the halo's normalisation at R_3** | 5.41/(C_law/M_b) = 0.603236 canonical / 0.546476 alt < 1; shortfall 1.6577x / 1.8299x. Not a no-go for the device seeded at 59.5 M_b. |

Check tally: **20/21 checks PASS**; the single frozen FAIL is C6b alt (the
split-family residual gate in absolute units — DEPARTURES D1, corrected reading
4/4). Numeric twins 4/4 fail on content, controls 4/4 pass. Lean twins 2/2 fail
to compile, controls 2/2 compile.

## 1. The dead doors read first: GAS1 and ELA1, and why this route differs

Both closed substance-search doors were read before any work, and neither is
re-opened:

- **GAS1** (`hy4_preview_push/HY4-1_GAS1_hot_gas_census/RESULT.md`, commit
  c5d897706f): **MISSING BARYONS EXCLUDED [AMOUNT AND AMPLITUDE]** on both
  footings. The gas that would bring the law's demand inside the cosmic budget
  is a fixed column Sigma_gas = a0/(pi G x_b^2) with x_b^2 = 5.41 x 6.41 =
  34.6781 (6.1627 canonical / 7.4477 alt Msun/pc^2) from 1.3 to 2.6 Mpc; it is
  284-574 (canonical) / 344-695 (alt) times the baryons in the volume and would
  move the outer amplitude from 1.4002 to 0.039 (canonical) of the law — it
  destroys the fit it was invoked to save.
  **Why this route differs:** this lane does not add, remove or re-measure any
  baryon. It asks whether the action plus the formation dynamics fix the
  normalisation of the conserved *charge* (rules 2 and 5) — a different object
  from the baryon census. Its result is consistent with GAS1: the amount is not
  a missing-baryon problem, and this lane shows it is not a formation-derived
  number either; it is a conserved modulus.
- **ELA1** (`hy4_preview_push/ELA1_elastic_medium/RESULT.md`, commit
  f4a6238a24): **ELASTIC SOLID FAILS AT S0 (+S2, B1)** on both footings (strain
  fires, W = J fires, the Bullet fires; the medium melts in 6/6 cluster rows).
  **Why this route differs:** no medium is hypothesised here. The cold component
  stays the record's gravitating field component; the lane tests the transport
  of its charge, not a constitutive relation.

Two earlier attacks on the same number are also closed and are not re-proposed:
**G0B_FIXED** (`deepseek_push/AGENTS_2026_12_10/G0B_FIXED/REPORT.md`, commit
c60f1b7e20) reads **NO SELECTION** — the recombination fixed point is the
attractor class or a measurement of a conserved charge (the 0.05% bridge is the
three-significant-figure rounding 3/5407); **G0B_HORIZON**
(`deepseek_push/AGENTS_2026_12_10/G0B_HORIZON/REPORT.md`, commit adf00b6307)
reads **NO** — the horizon ratio cancels and 16/3 is the fitted kappa. This
lane's route is the one those two leave open: the formation-set transport
normalisation itself.

## 2. What form B's formation-set normalisation IS, and what freedom remains

### 2.1 The record's rule, verbatim

Form B's six rules are adopted, not derived
(`closure_2026_11_29/FORM6_form_b_six_rules_adopted/FORM_B_SIX_RULES.md`, commit
61b5a0982e). The formation-set normalisation is the conjunction of:

- **Rule 2 (one conserved charge).** "The clock equation is a conserved current.
  The universe carries X = 5.41 units of its charge per unit of baryons."
- **Rule 5 (counted once).** "A halo is made of the charge its region brought. A
  hot system holds 5.41 times the baryons that fell into it."
- **Rule 6 (the joint, ADOPTED 2026-11-29, not derived).** "In a system slower
  than v*(z) the cold component is the law's own halo, unscaled, inside the third
  caustic of the clock's infall, R_3. Outside R_3 the rest of the system's share
  keeps the reference layout's shape." JCL1 (commit 05e0721a71) states that the
  joint is NOT CONSTRUCTIBLE in form B's action family in the member sense.

FRM1's formation reading states the same rule as an amount set at assembly:
X_f = M_C,f/M_b,f = X_L(g_b,f; a0), X_L = (sqrt(1 + 4 a0/g) - 1)/2
(`fable52_push/FRM1_formation_theory/RESULT.md`, commit 146fe95745;
`closure_2026_11_11/FINAL16_kappa_real/AMENDMENT_A1.md`, commit f639380e36,
separates the two clauses "formation-set" and "conserved"). The record's own
moving-clock instruction is to "evolve the enclosed clock charge as the
conserved variable" (`astra_63_push/THEORY.md`, commit fbb4b0d5be), and CLOSURE
step 3 asks to "integrate from cosmological initial conditions to the rule-6
target" and says plainly that "a fit to 5.41 does not establish transport"
(`astra_63_push/CLOSURE.md`, commit 6d19b7f2a9).

**So the formation-set normalisation IS, precisely: the normalisation of the
cold component by the charge its comoving region brought, transported
conservatively and required to equal the law's own halo inside R_3.** It is a
statement about a conserved current and a moving boundary — not a generation
mechanism, and not an equation for the total charge.

### 2.2 What freedom remains after the action is fixed

After the action is fixed, five things remain free, and the record says so where
it says them:

1. **The total charge (the amount).** Rule 2 is a conservation law; its integral
   over a comoving region is an integration constant. No equation of the action
   varies the total charge. This is the modulus this lane tests.
2. **The formation field g_b,f (equivalently the assembly radius/epoch).**
   FRM1's X_f depends on the baryon field at assembly; no record equation fixes
   g_b,f (FRM1 reports the cluster requirement g_b,f/g_bar = 0.098 as
   "unfalsifiable here").
3. **The stiffness length 1/mu (the L* slot).** The action's gradient-squared
   coefficient is an independent coupling; LSM1 (commit ba0e2fa0fd) reads NO
   MECHANISM / SCALE NOT FORCED and SKY1 (commit 6bd557d02d) KEY IN THE ACTION /
   SCALE NOT FORCED.
4. **The adopted closures BC1/BC2** of the local reduction (QW4 FROZEN, commit
   a5cf645c36) and the formation initial-data families.
5. **The joint's integer 3 and the switch v***, which are rules, not solutions
   (FORM_B_SIX_RULES; JCL1).

The lane's frozen question is exactly whether items 1 and 3 are forced by the
formation dynamics now available. They are not.

## 3. The derivation from the formation dynamics alone

### 3.1 The transport identity is exact: delivered = brought

For a charge-label flow X(tau, lambda) with X_lambda > 0, label charge density
c(lambda) >= 0, the physical density is

    rho = c(lambda) / (4 pi X^2 X_lambda),      dV = 4 pi X^2 X_lambda dlambda.

`norm_derive.py` (C3, `norm_derive.out`) verifies with sympy that the Lagrangian
continuity residual is EXACTLY ZERO:

    d rho/d tau + rho (2 X_tau/X + X_{tau lambda}/X_lambda) = 0,
    d/d tau [ rho * 4 pi X^2 X_lambda ] = 0.

The density is transported; the comoving charge per label is tau-independent.
The Lean theorem `enclosed_change_eq_net_delivery` (`QW5FormationNorm.lean`,
standard axioms) proves the finite version: the change of the enclosed charge
between two configurations equals the charge that entered minus the charge that
left — no creation term. The numerical ledger witness (3 seeds, 240 labels)
closes at worst 1.78e-14.

This is the exact content of "the delivered charge per unit comoving volume":
it equals the brought one, identically, at the stop, through the crossing, and
after any continuation. The formation dynamics can move charge; it cannot make
it.

### 3.2 The record's own formation device confirms it, with numbers

The S-cos device's label family is lambda = u^3 with X = u XM
(`fable52_push/FLD1_fold_reach/fld1_shells.py`, commit 0d9227c7d5:
XM = (Mb/((4 pi/3) nb0))^(1/3), MX = (4 pi/3) nb0 X^3). Its comoving density is
exactly constant:

    X_lambda = XM/(3 lambda^(2/3)),   dlambda/dV = 3/(4 pi XM^3).

C5 verifies this symbolically (residual exactly 0) and on N = 2400 grid points
(max relative deviation 6.66e-16). The delivered charge cannot exceed the brought
charge by any device step.

The record's own device, read-only:
- The S-cos patch is tuned with A* = 11.3 to a law-off turnaround of 59.5 M_b
  (CSD1 RESULT commit 0feba357f5; AMENDMENT_A2 commit 689e3a5513). A* is a
  fitted tuning, 2.0887x the cosmic share 5.41.
- At the benchmark it delivers D_3 = 0.08570 canonical / 0.07770 alt of the
  law's demand at R_3, with C_law/M_b = 8.9683 / 9.8998 (QW4_G0B_FLUX REPORT,
  commit cadf1c7f78). In share units that is a delivered charge at R_3 of
  **0.76858 / 0.76921 M_b = 0.142067 / 0.142184 of the cosmic share** (A3
  arithmetic, C7a exact). The seed is 11.3/5.41 = 2.0887 of the share; the
  delivery is 0.142 of it; neither number is 5.41.
- The delivered = brought ledger is reproduced on the stored runs (C4): R1
  canonical and R2 alt each have dQ_net = -100.0 = -lam_max exactly, residual
  max 9.492406860545088e-15, 240 crossings out and 0 in, at the record surface
  x_ta = 112.124742 / 123.272717; the conservative-merge rerun has 239 out / 0
  in with residual 2.4e-14 (QW5_FORMATION_ENERGY REPORT, commit 90d3ec0b8a; its
  verification is queued in its own note). The continuation and the merge change
  how the charge is carried, never how much of it exists.

**Exact answer to "the delivered charge per unit comoving volume at the
stop/continuation": it is the brought charge per unit comoving volume, to
machine precision, on both footings.** In the record's formation device that is
0.1421/0.1422 of the cosmic share at R_3, and 2.09x the share at seeding.

### 3.3 The stationary split family does not select the amount

The other place a normalisation could hide is the carrier equilibrium. At fixed
Q the split is unique (QW4 C4/C5), but the amount Q itself is not varied by the
Euler equation. C6 solves the frozen split BVP (BC1 C(x_in)=0, BC2 C_x(x_out)=0,
record `SplitSolver`, sha256 anchored before/after) on the benchmark annulus
[x_ta/25, x_ta] with the same shape Q_s = s * 100 (x/x_ta)^3 at four declared
amplitudes, both footings, N_x = 481:

| s | footing | residual | max abs p | C(x_ta) | min dC |
|---|---|---|---|---|---|
| 0.0541 | canonical | 2.120e-09 | 1.721e-05 | 5.299671 | 1.687e-05 |
| 0.5 | canonical | 4.399e-14 | 1.591e-04 | 48.980327 | 1.559e-04 |
| 1.0 | canonical | 1.088e-13 | 3.182e-04 | 97.960667 | 3.118e-04 |
| 2.0 | canonical | 2.374e-13 | 6.363e-04 | 195.921386 | 6.236e-04 |
| 0.0541 | alt | 1.451e-09 | 1.424e-05 | 5.299676 | 1.687e-05 |
| 0.5 | alt | 1.239e-07 | 1.316e-04 | 48.980379 | 1.559e-04 |
| 1.0 | alt | 6.548e-14 | 2.632e-04 | 97.960768 | 3.118e-04 |
| 2.0 | alt | 1.630e-13 | 5.264e-04 | 195.921579 | 6.236e-04 |

Every solution is admissible on the physical margins: |p| <= 6.4e-4 against the
0.995 subcap, C > 0 and strictly increasing, residual at or below the solver's
own relative tolerance (4/4 per footing, C6c PASS). A supplementary ladder
s = 1, 4, 8, 16 (a 16x span) passes the frozen ABSOLUTE residual gate 4/4 on
both footings (6.5e-14 .. 1.2e-12; max |p| 5.1e-3). The frozen absolute gate on
the two smallest declared amplitudes fails (3/4 canonical, 2/4 alt) for the unit
reason in DEPARTURES D1; the frozen gate is reported FAIL as written, and the
non-selection conclusion is carried by the solver-tolerance reading and the
ladder.

The algebraic side is proved in Lean: `held_p_ratio`, `held_p_mem`,
`held_C_eq`, `held_C_strictMono` — the held family p = T/(T+x^2),
C = T^2/(T+x^2) - 1 satisfies p/(1-p) = T/x^2, stays inside |p| < 1 for every
T >= 0, and C is strictly increasing in the amount T. Witnesses:
p(120, 112.124742) = 9.454806e-03, C = 0.134577; p(120, 123.272717) =
7.834861e-03, C = -0.059817; p(6.41, 112.124742) = 5.096051e-04, C = -0.996733.
The family is the record's "endpoint test" algebra (THEORY.md's held limit); it
has dC/dx < 0, so it is not a physical carrier density, and it is used only to
show that the stationarity algebra leaves T free. The admissible non-selection
witness is the split table above (DEPARTURES D4).

## 4. The five candidate origins

The alphabet was frozen before any run (FROZEN_CRITERIA section D5). No free
parameter enters any of them; the fitted values enter only in this comparison.

### 4.1 The share 5.41

- **A1 (conservation/modulus).** Predicts no value: the delivered charge per
  unit comoving volume equals the brought one (section 3.1). Exact.
- **A2 (the record's CMB ratio).** omega_d/omega_b = 0.1209/0.02236 =
  **5.406976744** canonical and 0.1209/0.02234 = **5.411817368** alt (R541E
  FROZEN_CRITERIA commit 43ef375d76, ge_numbers.py commit e9ad45e8e3). This
  matches 5.41 at -5.59e-4 and +3.36e-4 — because it IS the record's CMB fit.
  It is the definitional source of the fitted share, not a formation derivation
  (DEPARTURES D2).
- **A3 (the record's formation device).** A* = 11.3 = 2.0887x the share; the
  delivered charge at R_3 = 0.76858 / 0.76921 M_b = 0.142067 / 0.142184 of the
  share. A fitted tuning and a delivered fraction; neither is a derivation of
  5.41.
- **A4 (the local evolution amplitudes).** lam_max = 100 (and 50) = 18.484x /
  9.242x the share. Declared initial data, not a derivation.
- **A5 (the maximum delivered fraction if the whole cosmic share were
  delivered).** 5.41/(C_law/M_b) = **0.603236** canonical / **0.546476** alt,
  deficits 0.396764 / 0.453524. Below 1: the rule-6 target D_3 = 1 cannot be met
  at R_3 by the cosmic share alone (shortfall 1.6577x / 1.8299x). This is the
  NO-GO reported beside the word; the record's device seeds 59.5 M_b, 11x the
  share, which is why its pool is larger.

**Result for Q-A: no formation-internal candidate matches 5.41 (A3/A4/A5 do
not; A1 predicts no value; A2 is the fit). The formation dynamics conserves the
amount exactly and selects no value. FREE (proof).**

### 4.2 L*

- **B1 (the stiffness length).** 1/mu at the record's conditional benchmark
  mu = 198/Mpc = **5050.505 pc** (5.0505 kpc), 202.02x 25 pc. This is an input;
  LSM1's M1c already showed that identifying L* with 1/(198/Mpc) leaves "law
  deviation 0.97-1.00" (the screen swallows the law).
- **B2 (the fold-curing sound-speed length).** c_s2_crit r_M = (sigma_c^2/a0)
  with sigma_c = the pressure continuation's critical sound speed (QW5_CONT
  c_s2_crit = 6.494e-07 canonical / 6.043e-07 alt, commit f63dc6b0f7):
  **0.005943253 pc** canonical / **0.005030830 pc** alt. Ratios to 25 pc:
  2.3773e-4 / 2.0123e-4; ratios to the G6 floor 21.682 / 22.849 pc (VNT1,
  commit fbc4337128): 2.7411e-4 / 2.2018e-4 — 3648x / 4542x below the floor. The
  formation sound speed is 131 / 133 m/s; L* = 25 pc would need sigma_c =
  8497.511 / 9341.499 m/s, i.e. 64.9x / 70.2x larger.
- **B3 (the fold closing-speed length).** dV^2 r_M with the measured contact
  relative velocities dV = -8.08423527324198e-03 (R1 canonical) /
  -7.710065412999456e-03 (R2 alt) = **0.598122 pc** / **0.494884 pc**; ratios
  to 25 pc 0.023925 / 0.019795; below the G6 floor by 36.3x / 46.2x.
- **B4 (the action's velocity unit).** r_M = **9151.914 pc** canonical /
  **8325.054 pc** alt; 366.08x / 333.00x 25 pc.

**Result for Q-B: the only formation-internal formulas with no free parameter
(all of B2, B3; and the input scales B1, B4) give definite values, none within
2% of 25 pc, and the fold-curing candidate is 3.6-4.5 thousand times below the
record's own G6 floor. DERIVED-DIFFERENT (numbers); L* stays FITTED. The word is
issued on the declared candidates, not on a derivation of L* itself: the
identifications sigma_c = c_s (B2) and sigma_c = v_close (B3) are hypotheses
(DEPARTURES D6).**

## 5. What this establishes, and what it does not

It establishes, on the record's own local system and the record's own stored
formation runs:
- the exact transport identity (sympy 0; Lean theorem; numerical ledger
  1.78e-14) and its published confirmation (9.49e-15 / 2.4e-14);
- the exact comoving density of the S-cos device (3/(4 pi XM^3), residual 0;
  grid 6.66e-16);
- the delivered charge at R_3 in the record's device: 0.76858 / 0.76921 M_b =
  0.142067 / 0.142184 of the cosmic share, from a seed A* = 11.3 = 2.0887x the
  share (read-only numbers, exact arithmetic);
- that the stationary split family admits the amount as a free modulus (4/4 at
  the solver tolerance; a 16x ladder at the frozen absolute gate);
- that the record's CMB ratio is 5.406976744 / 5.411817368 (the fit itself) and
  that no formation quantity reproduces 5.41 without a fitted input;
- that the only formation-internal length candidates are 0.005943 / 0.005031 pc
  and 0.598 / 0.495 pc, both far from 25 pc and below the G6 floor.

It does not:
- say the fitted profiles are reached by formation (no turnaround analog in
  7/7 QW4 runs, in the multi-stream continuation, or in the merge; QW4 V4 is
  NOT EVALUATED and QW5_FORMATION_TAU's word is OPEN);
- say the formation dynamics fails to form a held state in the full coupled
  theory — only in the frozen local reduction, its IC families and its closures;
- derive 5.41, kappa, or L*; all stay FITTED;
- move G0b's D_3 (0.08570 / 0.07770) or any other record number;
- adopt rule 6 or any joint; rule 6 remains ADOPTED, not derived.

## 6. Checks, twins and Lean (the run tally)

`norm_derive.out` (C1-C8): 20/21 PASS. The one FAIL is C6b alt, the frozen
absolute residual gate on the split family (DEPARTURES D1), with the corrected
solver-tolerance reading 4/4 and the ladder 4/4 PASS. C1 reproduces the
benchmark chain from the record constants at <= 6.1e-7 relative on both
footings. C2 sympy residuals exactly 0. C3 sympy 0 and ledger 1.78e-14. C4
published ledger exact. C5 closed form exact. C7 candidate identities exact to
1e-15. C8 no target token in any derivation function and the target-tracking
masquerade rejected (it moves by 0.541 when the target moves 10%); the control
is independent.

Numeric twins (`norm_twins.out`): T1 drop the Jacobian — the continuity residual
is c X_{tau lambda}/(4 pi X^2 X_lambda), not 0, CLAIM FALSE; T2 double phantom —
residual +100 against 0, CLAIM FALSE; T3 Eulerian diagnostic without the
boundary flux — predicts 0 against the measured -100, CLAIM FALSE; T4
fitted-value masquerade — moves with the target, rejected. 4/4 twins fail on
content; 4/4 controls pass.

Lean (`norm_build.out`, `norm_axioms.out`, `norm_twins_lean.out`): 6 theorems
(`held_p_ratio`, `held_p_mem`, `held_C_eq`, `held_C_strictMono`,
`enclosed_change_eq_net_delivery`, `enclosed_unchanged_of_no_crossing`), every
axiom set exactly [propext, Classical.choice, Quot.sound], 0 sorry, built from
source in an empty folder outside the repository with the record lake build
folder off LEAN_PATH, 0 record modules in the import closure, 0 code lines
matching sorry/admit/axiom/native_decide/unsafe; twins T5 (drop x^2) and T6
(monotone reversed) fail to compile, controls compile; peak child RSS
5762.7 MiB; **QW5_FORMATION_NORM BUILD OK**.

First kill: **none fired against the lane.** The C6b alt FAIL is the frozen
instrument-units gate (D1), not a physics kill; every physics check passes.

## 7. Hypothesis sets attached to the headline numbers

- **Every dynamical number:** the record's local system (THEORY.md scope:
  fixed point baryon mass, spatially uniform mu, gamma = 0, no expansion term,
  one-sided edge limits), the frozen benchmark mu = 198/Mpc (MKV1 CONDITIONAL,
  commit 4db2d43d33), RGK1 node LMG = 10.75, ZG = 0.3, variant c, BC1/BC2
  closures, eta per footing; N_lambda = 240, N_x = 481 for frozen-engine runs.
- **Constants:** c = 2.99792458e8 m/s; G = 6.674e-11; Mpc = 3.0857e22 m and
  pc = 3.0857e16 m (the record's rgk1 convention, QW4_FORMATION; DEPARTURES D3);
  Msun = 1.989e30 kg. C1 reproduces r_M, eta, b, R at <= 6.1e-7.
- **The share:** 5.41 is the record's CMB fit; omega_d = 0.1209, omega_b =
  0.02236 canonical / 0.02234 alt, h = 0.674 (R541E FROZEN_CRITERIA commit
  43ef375d76; the ratio is A2). D_3, C_law/M_b, A* and the 59.5 M_b patch are
  read-only record results (QW4_G0B_FLUX commit cadf1c7f78; CSD1 0feba357f5 /
  689e3a5513). The derived fraction 0.142067/0.142184 is arithmetic on those.
- **L*:** fitted 25 pc (LSM1 ba0e2fa0fd); window floor 21.8 / 22.9 pc; G6 floor
  21.682 / 22.849 pc (VNT1 fbc4337128); c_s2_crit and dV from QW5_FORMATION_CONT
  (f63dc6b0f7; results e930afd0f8).
- **Footings:** canonical and alt computed and reported separately everywhere;
  no average, no pooled row.
- **Lean:** Lean 4.34.0-rc2, Mathlib 85e3a25e; axioms exactly standard; peak
  child RSS 5762.7 MiB.

## 8. Remaining open steps (named)

1. **A formation dynamics that reaches a held/turnaround state.** No run in
   QW4 (7/7), no multi-stream continuation, and no merge reaches an
   outer-shell turnaround analog; QW4 V4 is NOT EVALUATED. Until one does, no
   formation route can compare its output with the six fitted profiles, and the
   normalisation cannot be read off an end state.
2. **A charge-amplitude equation.** The conserved modulus is the precise
   obstacle: the action varies the split at fixed Q but never Q itself. A term
   outside form B's action family that fixes it is the JCL1 §9 target (source
   the law without the conserved charge, hold two lengths, pay the switch,
   carry energy away); this lane sharpens why one is needed.
3. **A derivation of the cosmic share from cosmological initial conditions.**
   Not available: G0B_FIXED (NO SELECTION, commit c60f1b7e20) and G0B_HORIZON
   (NO, commit adf00b6307) stand, and this lane adds the transport statement.
   5.41 remains the CMB ratio 5.406976744 / 5.411817368.
4. **A mechanism fixing L\*.** LSM1's NO MECHANISM / SCALE NOT FORCED and SKY1's
   KEY IN THE ACTION / SCALE NOT FORCED stand; this lane's B2/B3 candidates are
   the formation-internal lengths and they differ from 25 pc and sit below the
   G6 floor.
5. **The sigma_c identification.** Before any L* candidate can be called
   derived, the record needs a physical derivation that the cold component's
   velocity dispersion is the fold-curing sound speed (or another formation
   velocity). At present B2's 131/133 m/s and 25 pc's required 8.498/9.341 km/s
   are 65-70x apart.
6. **A 2400-shell post-crossing device run.** The S-cos device has not been
   re-run with the multi-stream continuation switched on before the crossing and
   the donor/energy ledger; D_3 stays 0.08570 / 0.07770. QW5_FORMATION_ENERGY's
   A5/A6/R3 drift gates also remain FAIL and need a re-frozen instrument
   (its open 1).
7. **The fold-tracking continuum tau\*.** QW5_FORMATION_TAU's word is OPEN: the
   node and cell families do not converge; only the edge family gives a finite
   limit (T = 210.18238505206168 canonical / 242.29507672282762 alt), so even
   the crossing time is convention-dependent.
8. **Physical matching and the pressure family.** BC1/BC2 sensitivity is
   untouched (QW4 D1), and the pressure continuation is a declared comoving-fluid
   polytrope; isothermal/stratified and layer-stress channels are not run.
9. **The inner family and the central charge.** The q2 < 0 family beyond
   degree-7 and a record-supplied central charge profile (QW5_INNER_MATCH /
   QW5_Q2NEG open items) are not touched here.

## 9. Fixed paragraph

These are statements about the record's local system and its stored formation
runs, on the adopted boundary closures, at the benchmark stiffness, for the
declared initial-data and continuation families: they say that the formation-set
normalisation of form B is a transport statement — the delivered charge per unit
comoving volume equals the brought charge exactly, at the stop, through the fold
caustic and after the multi-stream continuation and the conservative merge; that
the stationary split family admits the amount as a free modulus; that the
record's own device seeds A* = 11.3 (2.0887x the cosmic share) and delivers
0.1421/0.1422 of the share at R_3; that no formation-internal quantity
reproduces the fitted share 5.41 (the matching number is the record's CMB ratio
5.406976744/5.411817368) and the formation-internal lengths give 0.005943/
0.005031 pc and 0.598/0.495 pc against the fitted 25 pc; and that even perfect
delivery of the whole cosmic share cannot reach the rule-6 target at R_3. They
do not say the fitted profiles are formed, do not derive 5.41, kappa or L*,
adopt nothing, and change no gate word. kappa = 1/2, 5.41 and L* stay FITTED;
rule 6 stays ADOPTED, not derived.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
