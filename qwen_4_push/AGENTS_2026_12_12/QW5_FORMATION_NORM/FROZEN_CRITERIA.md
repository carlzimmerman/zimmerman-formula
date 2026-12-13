# QW5_FORMATION_NORM — FROZEN CRITERIA

Lane `qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_NORM`, wave 2026-12-12. This
file is committed ALONE, before any script, number, Lean file or capture exists in
this folder. It freezes the question, the candidate alphabet, the thresholds, the
controls, the twins, the failure rules and the words. Nothing here is a result.

Information only; adopts nothing; changes no gate word. kappa = 1/2, the share
5.41 and L* are FITTED. Footings are canonical (a0 = 9.3603e-11 m/s^2) and alt
(a0 = 1.1312e-10 m/s^2), graded separately and never pooled. No network. No
fabricated number. A honestly reported negative is a deliverable.

Termination line (verbatim, every deliverable):
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.

## 0. What this lane is, and what it is not

The record names the formation-set normalisation as form B's last open piece:
the amount of the cold component is set when a system forms and conserved
afterwards (rule 2 + rule 5), and rule 6 requires that inside the third caustic
R_3 the cold component is the law's own halo, unscaled. QW4_FORMATION stops at
shell crossing in 7/7 runs; QW5_FORMATION_CONT characterizes the fold caustic
and supplies two action-derived continuations (multi-stream, pressure);
QW5_FORMATION_ENERGY derives the comoving energy, regularizes the continuation
by a conservative merge and reruns the stop; QW5_FORMATION_TAU tracks the fold
on a continuum interpolant. This lane asks whether that machinery DERIVES the
normalisation, with no fitting allowed.

This lane does NOT re-open the two closed substance-search doors and does not
re-propose their objects:
- GAS1 (HY4-1) closed the missing-baryon exit on amount and amplitude
  (`hy4_preview_push/HY4-1_GAS1_hot_gas_census/RESULT.md`, commit c5d897706f).
  This lane does not add, remove or re-measure baryons; it tests the conserved
  charge's normalisation, a different object.
- ELA1 closed the isotropic elastic solid at S0 (+S2, B1)
  (`hy4_preview_push/ELA1_elastic_medium/RESULT.md`, commit f4a6238a24). This
  lane does not hypothesize a medium; the cold component stays the record's
  gravitating field component.
- The record's own statements of form B, rule 6 adopted-not-derived and the
  formation-set normalisation are read first and quoted in SOURCES.md:
  `closure_2026_11_29/FORM6_form_b_six_rules_adopted/FORM_B_SIX_RULES.md`,
  `closure_2026_11_28/JCL1_joint_closure_statement/JOINT_CLOSURE_STATEMENT.md`,
  `qwen4_push/START_HERE.md`, `astra_63_push/THEORY.md`, `astra_63_push/CLOSURE.md`,
  `fable52_push/FRM1_formation_theory/RESULT.md`,
  `closure_2026_11_11/FINAL16_kappa_real/AMENDMENT_A1.md`.

## 1. Frozen question

Q-A (the normalisation, primary). Does the record's action together with the
formation dynamics now available (fold caustic, multi-stream continuation,
pressure continuation, conservative merge, 7/7 stops, fold-tracked tau*) derive
the amount normalisation of form B's cold component — equivalently, is the
delivered charge per unit comoving volume at the stop/continuation, and hence
the origin of the share 5.41, forced by the action + dynamics, or free?

Q-B (L*, secondary). Does the same formation dynamics force the action's
stiffness (screen) length L*, or leave it free?

The two questions are graded separately; the lane word is the Q-A word, with the
Q-B word and numbers reported beside it.

## 2. Frozen definitions

D1. The formation-set normalisation. Rule 2: one conserved charge, "the universe
carries X = 5.41 units of its charge per unit of baryons". Rule 5: "a halo is
made of the charge its region brought". Rule 6: inside the third caustic R_3 the
cold component is "the law's own halo, unscaled"; outside R_3 the reference
layout's shape. In FRM1's formation reading the amount is set at formation,
X_f = M_C,f/M_b,f = X_L(g_b,f; a0), X_L = (sqrt(1 + 4 a0/g) - 1)/2, and conserved
afterwards. The normalisation this lane tests is the map
  (charge brought per unit comoving volume at formation) -> (enclosed charge at
  the stop/continuation and at R_3),
with the option that the action's own dynamics fixes the map's value.

D2. Delivered charge per unit comoving volume. For a charge-label flow
X(tau, lambda), X_lambda > 0, label charge density c(lambda) >= 0, define
  rho = c(lambda) / (4 pi X^2 X_lambda),   dV = 4 pi X^2 X_lambda dlambda.
The delivered charge through a surface between two states is the net label
charge that crosses it. Exact identity to be proved (Lean) and verified
(sympy/numerics):
  change of enclosed charge = labels entering minus labels leaving.
No source term exists; the flow is transport.

D3. The held family. In the held limit of `astra_63_push/THEORY.md`,
T = 1 + Q, the exact one-parameter family is
  p(T,x) = T / (T + x^2),   C(T,x) = T^2/(T + x^2) - 1 = (T - 1) - x^2 p,
with |p| < 1 for every T >= 0 and x != 0, and C strictly increasing in T.
This family is algebraic; it certifies that the stationarity algebra alone does
not select the amount.

D4. The stationary split family at fixed shape. On the benchmark annulus
[x_ta/25, x_ta] with Q_s(x) = s * 100 (x/x_ta)^3 and the record's frozen
`SplitSolver` (BC1 C(x_in) = 0, BC2 C_x(x_out) = 0, eta per footing), solve at
amplitudes s in {0.0541, 0.5, 1, 2}. A run is admissible iff solver ok, residual
<= 1e-9 and max|p| <= 0.995. At least three distinct amplitudes must be
admissible; this is the non-selection witness at the stationary level.

D5. Candidate alphabet (declared BEFORE any run; all formulas are read-only
record quantities or one-line combinations of them, with NO free parameter):

Q-A candidates (the amount / the share):
- A1 conservation/modulus: the delivered charge per unit comoving volume equals
  the brought one (D2). It predicts no value.
- A2 the record's CMB ratio: omega_d/omega_b with omega_d = 0.1209 and
  omega_b = 0.02236 canonical / 0.02234 alt, h = 0.674
  (`closure_2026_11_10/R541E_b_minus_l_variant/FROZEN_CRITERIA.md`).
- A3 the record's formation device: the S-cos charge amplitude A* = 11.3,
  fitted in CSD1 to turn around 59.5 M_b with the law off, and the delivered
  fraction D_3 = 0.08570 canonical / 0.07770 alt at the benchmark
  (`closure_2026_11_14/CSD1_charge_delivery_at_the_caustic/RESULT.md`;
  `qwen_4_push/AGENTS_2026_12_11/QW4_G0B_FLUX/REPORT.md`).
- A4 the local evolution amplitudes lam_max = 100 (and the 50 variant) of
  QW4_FORMATION's frozen initial data.
- A5 the maximum delivered fraction if the whole cosmic share were delivered:
  5.41 / (C_law/M_b) with C_law/M_b = 8.9683 canonical / 9.8998 alt at R_3
  (`QW4_G0B_FLUX/REPORT.md`).

Q-B candidates (L*):
- B1 L* = 1/mu, the carrier stiffness length, at the record's conditional
  benchmark mu = 198/Mpc (`closure_2026_12_11/MKV1_muk_census_verify/RESULT.md`;
  `astra_63_push/THEORY.md`).
- B2 L* = c_s2_crit * r_M, the fold-curing sound-speed length, with
  c_s2_crit = 6.494e-07 canonical / 6.043e-07 alt and r_M = 2.824006e20 m
  canonical / 2.568862e20 m alt (`QW5_FORMATION_CONT/REPORT.md`; benchmark r_M
  from `QW4_FORMATION/REPORT.md`).
- B3 L* = dV^2 * r_M, the fold closing-speed length, with the contact relative
  velocities dV = -8.08423527324198e-03 (R1 canonical) and
  -7.710065412999456e-03 (R2 alt) (`QW5_FORMATION_CONT_results.json`).
- B4 L* = r_M, the action's own velocity unit length (v_unit^2 = a0 r_M).

Fitted comparison values (may appear ONLY in the comparison block, never in a
derivation function; see C8): the share 5.41 (record, 3 s.f.); L* = 25 pc
(`closure_2026_12_10/LSM1_screen_length_mechanism/RESULT.md`, commit
ba0e2fa0fd); LSM1/HFX1 window floor 21.8 pc canonical / 22.9 pc alt; the G6
floor 21.682 pc canonical / 22.849 pc alt
(`closure_2026_11_20/VNT1_oort_comets_form_b/FROZEN_CRITERIA.md`, commit
fbc4337128).

## 3. Frozen thresholds and word rules

Match tolerances (frozen to the record's quoted precision):
- A candidate for 5.41 MATCHES iff |candidate/5.41 - 1| <= 1e-3.
- A candidate for L* MATCHES iff |candidate/(25 pc) - 1| <= 2e-2 AND the
  candidate lies at or above the G6 floor (21.682 pc canonical / 22.849 pc alt).
- A candidate is DERIVED-DIFFERENT iff it is a definite value of a declared
  formula with no free parameter and it does not match by the above.

Word rules:
- **NORMALISATION DERIVED (matches, scope)** for Q-A iff a candidate matches
  5.41 by the tolerance AND the formation dynamics selects it (it is not merely
  a record input re-quoted). For Q-B iff a candidate matches L* by its
  tolerance.
- **DERIVED-DIFFERENT (numbers)** iff a declared candidate gives a definite
  value outside the tolerance; the value, ratio and hypothesis set are printed,
  and the fitted value stays FITTED (for Q-A, 5.41 stays FITTED).
- **FREE (proof)** iff all three hold: (i) the transport identity D2 is exact
  (sympy residual exactly 0 and the Lean ledger theorem), so the amount enters
  only through initial data; (ii) the stationary split family is non-unique in
  amount (D4, >= 3 admissible amplitudes) and the published dynamics admits at
  least two amplitudes (QW4 lam_max = 100 and 50, quoted); (iii) no candidate in
  the D5 alphabet matches by the tolerance. The proof is then the conservation
  identity plus non-selection; the fitted value stays FITTED.
- **OPEN (exact step)** iff any of (i)-(iii) cannot be evaluated or the
  derivation scripts fail their checks; the exact missing step is named.
- **NO-GO** iff, in addition, the exact inequality A5 shows that the whole
  cosmic share delivered cannot meet the rule-6 target at R_3 (A5 < 1 on both
  footings). A5 is reported beside the word, never used to upgrade it.

Lane word = the Q-A word. The Q-B word is reported beside it in the same
verdict table. No word is adopted for the record; this lane changes no gate word.

House words for individual steps: PROVED (scope) / PROVED MODULO <named step> /
OPEN (step) / REFUTED / NOT EVALUATED / STATEMENT FALSE. Claim closure only for
the scope established.

## 4. Frozen checks

C1 constants and benchmark: reproduce the QW4 benchmark values (r_M, x_ta, R, b,
eta) from the record inputs to <= 1e-6 relative; print every constant with its
source. Both footings separately.
C2 held identities: sympy residuals exactly 0 for D3's identities; bounds
0 <= p < 1 and strict monotonicity in T verified symbolically/numerically and in
Lean.
C3 transport identity: sympy residual exactly 0 for D2's Lagrangian continuity
statement; numerical residual <= 1e-12 on a declared smooth synthetic flow; the
Lean ledger identity proved.
C4 published ledger: reproduce from the stored results that delivered = brought:
net delivered = -lam_max exactly; ledger residuals 9.492406860545088e-15
(QW5_FORMATION_CONT) and 2.4e-14 (QW5_FORMATION_ENERGY); counts 240 out / 0 in
and 239 out / 0 in. Tolerance <= 1e-13.
C5 S-cos comoving density: verify the closed form lambda = u^3,
X_lambda = XM/(3 lambda^(2/3)), dlambda/dV = 3/(4 pi XM^3) exactly (sympy) and on
the record's grid values (residual <= 1e-13).
C6 split family: D4; >= 3 of 4 amplitudes admissible, per footing.
C7 candidate arithmetic: compute every D5 candidate with its hypothesis set;
report value, ratio to the fitted comparison, and (for L*) the G6 floor ratio.
C8 no-fit audit: the derivation section of the scripts must not contain the
target literals 5.41, 25, 21.682, 22.849 as inputs; a source scan reports 0
occurrences of target literals in derivation functions; the target-tracking twin
(T4) must fail.
C9 twins: 4/4 numeric twins fail on content; 4/4 numeric controls pass; 2/2
Lean twins fail to compile; 2/2 Lean controls compile.
C10 Lean: every theorem under the lane namespace has axioms exactly
[propext, Classical.choice, Quot.sound]; zero sorry/admit; build from source into
an empty folder OUTSIDE the repository with the record lake build folder off
LEAN_PATH; #print axioms over every theorem; peak resident memory printed; the
run ends QW5_FORMATION_NORM BUILD OK only if all hold.

## 5. Twins (must fail on content) and controls (must pass/compile)

Numeric twins (Python; each asserts a statement this lane measures to be false
and exits nonzero with a CLAIM FALSE message; its control asserts the true
companion and exits 0):
- T1 drop the Jacobian: rho = c/(4 pi X^2), omitting X_lambda; the continuity
  identity must fail. Control T1c: with X_lambda, residual 0.
- T2 double-count the phantom: delivered = 2 x brought; the ledger residual is
  +lam_max. Control T2c: delivered = brought; residual 0.
- T3 Eulerian diagnostic: delivery computed as the fixed-Eulerian interior
  integral with no moving-boundary flux (i.e. dQ/dtau = S = 0); it predicts no
  delivery against the measured net -lam_max. Control T3c: with the boundary
  term, ratio 1.
- T4 fitted-value masquerade: a formula that reads a target and returns it; the
  target-tracking check (evaluate at target and at target x 1.1; a derived
  number must not move) must reject it. Control T4c: the free-modulus statement
  is target-independent and passes at both target values.

Lean twins (must fail to compile; errors inside the twin file):
- T5 drop x^2: claims p/(1-p) = T/x instead of T/x^2.
- T6 monotone reversed: claims the held carrier is antitone in the amount.
Controls: the same files with the mutation undone must compile (twins/controls/).

A twin that passes means the corresponding criterion is wrong; it is recorded in
DEPARTURES.md and the affected check is downgraded, never waived.

## 6. Lean plan

File `QW5FormationNorm.lean`, namespace QW5FormationNorm, six theorems:
held_p_ratio, held_p_mem, held_C_eq, held_C_strictMono,
enclosed_change_eq_net_delivery, enclosed_unchanged_of_no_crossing.
Build script `build_norm.py` follows
`closure_2026_12_11/SLP1_radial_slip/build_slp1.py` with REPO = LANE/../../.. .
Only Mathlib is imported (no record module), so the record lake build folder is
still removed from LEAN_PATH and the build is from source for every lane module.
Witnesses: the held identities are non-vacuous at (T, x) = (120, 112.124742) and
(120, 123.272717); the ledger theorem is non-vacuous on charges (1, 3) with
surface r = 2 and positions (1, 3) -> (3, 4); these witnesses are printed.

## 7. Hypothesis sets (printed with every number)

- Benchmark: mu = 198/Mpc (MKV1 CONDITIONAL constant-stiffness benchmark), RGK1
  node LMG = 10.75, ZG = 0.3, variant c through the record loader, BC1/BC2
  closures, eta per footing; N_lambda = 240, N_x = 481 where a frozen engine run
  is used.
- Constants: c = 2.99792458e8 m/s; G = 6.674e-11; 1 Mpc = 3.0856775814913673e22
  m; 1 pc = 3.0856775814913673e16 m; 1 Msun = 1.989e30 kg.
- Share inputs: omega_d = 0.1209, omega_b = 0.02236 canonical / 0.02234 alt,
  h = 0.674 (R541E FROZEN_CRITERIA, commit pinned in SOURCES.md); the fitted
  share 5.41 is the record's CMB fit.
- L* inputs: L* = 25 pc fitted; window/floor numbers from LSM1 and VNT1 as
  pinned above.
- Continuation numbers: c_s2_crit and dV from QW5_FORMATION_CONT (commits
  f63dc6b0f7 and the results file e930afd0f8); ledgers from the same and from
  QW5_FORMATION_ENERGY (report on disk, commit 90d3ec0b8a, verification queued
  by its own note); tau* from QW5_FORMATION_TAU (word OPEN, commit e930afd0f8).
- Footings never pooled; every footing-dependent number reported separately.

## 8. Deliverables and reproduction

FROZEN_CRITERIA.md (this file, committed alone first), REPORT.md, DEPARTURES.md,
SOURCES.md, `norm_core.py`, `norm_derive.py`, `norm_twins.py`, captured
`norm_derive.out`, `norm_twins.out`, `QW5_FORMATION_NORM_results.json`,
`QW5FormationNorm.lean`, `build_norm.py`, captured `norm_build.out`,
`norm_axioms.out`, `norm_twins_lean.out`, `norm_anchors.out`, `twins/` and
`twins/controls/`. `_scratch/` stays untracked.

Reproduction (from the repo root):
```
python3 -B qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_NORM/norm_derive.py \
  > qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_NORM/norm_derive.out 2>/dev/null
python3 -B qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_NORM/norm_twins.py \
  > qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_NORM/norm_twins.out 2>/dev/null
python3 -B qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_NORM/build_norm.py \
  /tmp/qw5_formation_norm_build  (empty folder OUTSIDE the repository)
```

## 9. Frozen outcome table (to be filled by REPORT.md, not here)

| item | word | what it means |
|---|---|---|
| Q-A the amount / share 5.41 | NORMALISATION DERIVED / DERIVED-DIFFERENT / FREE / OPEN / NO-GO | rules in section 3 |
| Q-B L* | same vocabulary | rules in section 3 |
| lane word | = Q-A word | Q-B reported beside |

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
