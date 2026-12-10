# FPC1 closing addendum A7 — the closed chain

Lane FPC1, 2026-12-10. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* stay FITTED on the gate card. Footings never pooled (one footing per instance; the master
holds for each). The cold component is cold dark energy. Criteria: `FROZEN_CRITERIA_CLOSED.md` (committed alone first).

## The word

**CHAIN CLOSED (CONDITIONAL).** `FPC1_CLOSED.lean` compiles; 27 declarations, axioms propext / Classical.choice /
Quot.sound only, 0 sorryAx, no `sorry` / `axiom` / `native_decide` (`fpc1_closed_axioms.out`). One premise structure
`ClosedPremises`, one master `closed_chain`, one joint witness per footing (`closed_consistent`), the three twins fail
(`fpc1_closed_mutate.out`), and every link of CHAIN.md (1-10 and Addenda A1, A2, A4-A6) is a conjunct or a field (map
below). CONDITIONAL means: true given the premises in the ledger, nothing more.

## Block 1: premises (one structure, `FPC1Closed.ClosedPremises`)

- Cap principle within the AQUAL class: 1/(g - g_N) = 1/g + 1/a0 for g_N = mu_q(g/a0) g; F_q' (s) = mu_q(sqrt s).
  `Core.cap`, `Core.μq`, `Core.Fq`, `Core.Fq_deriv`
- Vacuum postulate: there is L > 0 with G rho L = c^2/L and c^2 = 2 a0 L, rho = the footing's density. `FirstPrinciples.vac`
- Einstein's equation on flat FRW, content rho_L + n + X n, pressure -rho_L. `ClosedPremises.E` (`EinsteinFRW.efe`)
- The action's static functional L_static = -(a0^2/K) Fj(|grad Phi|^2/a0^2) + mu_K^2 (Phi + C)^2/(2K) - rho Phi - Lambda/(2K)
  and a spherical solution of its EL. `ClosedPremises.A`, `ClosedPremises.S` (`SphData.EL_zero`)
- Ties: A.a0 = a0, A.K = 4 pi G. `ClosedPremises.a0_tie`, `ClosedPremises.K_tie`
- Rule 6 at the static equation: mu_K^2 (Phi + C) = 0 on r > 0. `ClosedPremises.cold` (`ColdTermAbsent`)
- Screen key (Yukawa form): host slope 0 < m < 1. `ClosedPremises.m`; the P14 step itself is DRV1's `P14Screen.field`
- No slip: dPhi_lens/dr = g. `ClosedPremises.noSlip`
- Clock sector: smooth Phi, xi, chi. `ClosedPremises.clock`, `clock_smooth`
- Measured: G, c, H0, Omega_L, X = 541/100, L*, the footing. `Core.*`, `FirstPrinciples.X_measured`

## Block 2: theorems (`FPC1Closed.closed_chain P : T8Holds P ∧ ScreenHolds P ∧ ActionLawHolds P ∧ ClockHolds P ∧ KappaHolds P ∧ ScopeHolds`)

- (a) `T8Holds` = `FPC1.T8_full_chain` verbatim, for the sphere `P.capSphere` BUILT from the action's sphere
  (`ClosedPremises.capSphere`, `cap_EL`): mu = x/(1+x), F forced; g = nu(g_N/a0) g_N; g_N = g^2/(a0 + g);
  0 <= g - g_N <= a0; deep form; v^4 -> G M a0; phantom density >= 0; a0 = c H0/Z (alt) or sqrt(Omega_L) c H0/Z
  (canonical), 5.7888 < Z < 5.7889; n = n0/a^3; H^2/H0^2 = (1 + X) Omega_b a^-3 + Omega_L; Newton inside L*, the law
  outside; Friedmann and rho_L constant from Einstein; lensing = g under no slip; M_b/M_tot = 100/641 under rule 5;
  rule 6's joint (join, continuity, monotone, counted once, v* falls); a0 constant in time; PN rows under the clock map.
- (b) `ScreenHolds`: m/(1 - m + (L*^2 m/2) k^2) = chi0/(1 + lam^2 k^2) (`kernel_lorentzian`); lam = L* iff m = 2/3
  (`lam_eq_Lstar_iff`); Yukawa excess <= G M/L*^2 inside, within (1 + N) e^-N of G M chi0/r^2 at r >= N lam, the step
  is the same L* (`chain_screen_yukawa`).
- (c) `ActionLawHolds`: the action's EL with the cold term absent gives div[muB(|Phi'|/a0) Phi'] = K rho r^2-form, the
  law g_N = muB(g/a0) g = g^2/(a0 + g) and the cap identity (`L5_link`); the same law at the principles' a0 (`a0_tie`)
  agrees with the cap sphere's law (`T6_chain` item 2), and the two spheres are one (g = Phi', g_N equal, by
  construction); F_q = 2 Fj, the action's F (`L5_converse`).
- (d) `ClockHolds` (K, mu_K the action's): d_t N + d_x(-xi_x N) + EL_xi = 0 (`xi_conservation_covariant`);
  EL_Phi = Lap Phi/K - rho_b - N (`phi_source_general`); v = -xi_x and v_t + v v_x = psi_x - Phi_x
  (`dust_euler_sq_plus`, `vel_covariant`); omega^2 < 0 iff s_q = +1, and growth at s_q = +1 (`jeans_iff_sq_plus`).
- (e) `KappaHolds`: a0 = (1/2) c sqrt(G rho) (`T4_kappa_half`) = DRV1's a0 with kappa = 1/2 (`a0_eq`); the vacuum
  postulate holds at kappa c sqrt(G rho) iff kappa = 1/2 (`T4_iff`).
- (f) `ScopeHolds` (P-independent, `scope_holds`): joint witness on each footing (`closed_consistent`); the five
  not-derived statements (Block 3); the cold term's sizes > 4e12, > 3e8, < 2e-8 times 4 pi G rho_b/c^2 (`L4_*_ratio`);
  null slowness |n - (1 - Phi - Psi)| <= 20 (Phi^2 + Psi^2) (`null_slowness`); M5 below.
- M5 (stretch, PROVED): for JSS1's first-order reduction L = -rho S - K rho^2/(2 mu^2) + P d_x S - W - Phi_x^2/(8 pi G)
  - rho_b Phi, S = theta_t + theta_x^2/2 + Phi, the theta EL built from jet partials by `HasDerivAt` equals
  d_t(rho + P_x) + d_x(theta_x (rho + P_x)) (`theta_EL`; sign +, no symmetry hypothesis used).

## Block 3: not derived (`section NotDerived`, also inside `ScopeHolds`)

- kappa: for every kappa' > 0 a model of everything but the vacuum postulate has a0 = kappa' c sqrt(G rho); the
  postulate holds iff kappa' = 1/2. `ND_kappa_free` (= `T7a_kappa_free`)
- X and L*: every X' >= 0, L' > 0 satisfy all principles. `ND_X_Lstar_free` (= `T7b_X_Lstar_free`)
- L* in the Yukawa form: every L' > 0 carries a screen. `ND_Lstar_yukawa_free` (= `FPC1A2.Lstar_free`)
- Rule 6's joint does not contain the cold-term condition. `ND_P16_not_enough` (= `L5_P16_not_enough`)
- Inside (A) the condition is mu_K = 0 on the region. `ND_cold_iff_muK_zero`; for P: `ND_premises_muK_zero`

## Premise ledger (machine-derived: `fpc1_closed_premises.out`; 38 top-level + 44 nested = 82 fields)

Top level (`ClosedPremises`, with `FirstPrinciples` and `Core`), 38 fields:

| type | fields | n |
|---|---|---|
| PRINCIPLE | cap, μq, Fq, Fq_deriv (cap principle, AQUAL class); vac, a0 (vacuum postulate and the scale it fixes); E (Einstein's equation); A (the action's static functional) | 8 |
| RULE | cold (rule 6, `ColdTermAbsent`); m (screen key, Yukawa form) | 2 |
| MEASURED | G, c, H0, ΩΛ, X, X_measured (5.41), Lstar, footing (a convention) | 8 |
| CITED STEP | noSlip (P12) | 1 |
| EXISTENCE / REGULARITY | hG, hc, hH0, hΩΛ, X_nonneg, Lstar_pos, a0_pos, m_pos, m_lt_one, M_pos, ρ_nonneg (positivity); Fq_cont, clock_smooth (regularity); Fq_zero, a0_tie, K_tie (normalisations / ties); S, dΦ, clock (solutions exist) | 19 |

Nested, 44 fields:

| structure | PRINCIPLE | CITED STEP | EXISTENCE / REGULARITY |
|---|---|---|---|
| `EinsteinFRW` (17) | efe | matter_conserved (separate conservation of the non-Lambda sector) | a, a', a'', n, n', ρL, ρL'; G_pos, X_nonneg, a_pos; da, da', dn, dρL; a_zero |
| `ActionStatic` (8) | a0, K, μK, C, Λ (parameters of L_static) | | a0_pos, K_pos, μK_nonneg |
| `SphData` (10) | EL_zero (the action's static EL) | | φ, ρ, M, gN; g_pos, g_diff, reg; newton (g_N = G M/r^2), mass (M' = 4 pi r^2 rho) |
| `FPC1A6.Fld` (6) | | | Phi, xi, chi, rho, sw, cham |
| `FPC1A6.SmF` (3) | | | Phi, xi, chi smooth |

Totals: PRINCIPLE 15, RULE 2, MEASURED 8, CITED STEP 2, EXISTENCE / REGULARITY 55.

Content carried by definitions or by hypotheses inside the conclusion (not fields; named so nothing is hidden):
RULE P14 step = DRV1 `P14Screen.field` (inherited definition, SPINE S12b POSTULATE); RULE 5 = `P15CountedOnce`
(hypothesis of the R5 conjunct); RULE 6 joint = `P16Joint` (hypothesis of the R6 conjunct); CITED STEP the clock map
`P13ClockMap` and the Foster-Jacobson formulas `alpha1FJ`, `alpha2FJ`, c_T (hypothesis / DRV1 definitions); CITED
STEP the covariant-to-static reduction (A) -> L_static (A5 starts at `Ldens`); CITED STEP the clock sector's zero
stress on FRW (folded into `efe`'s right-hand side, QX17B); CITED STEP the covariant composite psi = -ln Q (A6 `LagG`
with (s_t, s_q) = (-1, +1), sympy); MEASURED convention the canonical identification rho_L(0) = Omega_L rho_crit(H0)
(hypothesis of the A0 conjunct); `Footing` / `rhoFoot` (the footing's density, MEASURED convention).

## Link map (CHAIN.md -> where it sits)

1 cap: field `cap`; consequences in (a), (c). 2 mu forced and 3 F forced: (a) item (0); (c) F_q = 2 Fj. 4 kappa: (e).
5 footing: field; (a) item (7). 6 FirstPrinciples -> FormB: (e) `a0_eq`. 7 static sphere: P2 now a theorem (built
`capSphere` from `EL_zero` + `cold`), P3 / P4 = `SphData` fields. 8 T6 items (0)-(10): (a). 9 consistency: (f) and
`closed_consistent`. 10 independence: (f), Block 3. Lensing, rule 5, rule 6, PN: (a). A1: (a) and (f) null slowness.
A2: (b), (f). A3: a reconciliation, cited only. A4: superseded by A6 for conservation (A4's C1 is the slipped
composite); C2 = (d) Poisson source. A5: (c), (f). A6: (d). M5: (f).

## Outside the implication

- The gate card (data comparison, the graded rows) is not in the Lean.
- The joint witness uses placeholder numbers (G = c = H0 = 1, Omega_L = 0.7), de Sitter (n = 0) as background, the
  unit-gradient sphere Phi = r (rho = 2 muB(1/a0)/(K r)) and A6's polynomial clock fields: it shows the premises are
  jointly satisfiable, not that a physical galaxy realises them. `A.Λ` and `A.C` are not tied to E (Lambda does not
  enter the EL; C enters only the cold term, which `cold` removes). The clock fields are not tied to the sphere's Phi.
- DRV1's five OPEN rows (residual text from SPINE.md's final table; no row relabelled):
  - S2b, continuum existence and regularity of the AQUAL field (H^1, Poincare, Rellich). Master: existence enters only
    as the EXISTENCE premise `S` (spherical, C^1 field); the 3-D continuum existence is not used.
  - S10c-disc, no scorecard AQUAL row from a consistent variational lattice; continuum limit. Master: not used.
  - S12d, covariant PN variation is sympy; held clock vs moving source NOT DERIVABLE; items (b)-(d), (f). Master: the
    PN conjuncts use the clock map and the Foster-Jacobson formulas as CITED STEPs; the open items are not used.
  - S13d, CMB hierarchy regression failed (R3n, R3n2). Master: not used.
  - S14b, G8b's continuum hypotheses H-W, H-R, H-T; quadratic action is sympy. Master: not used (the Jeans sign in (d)
    is plane-wave algebra, not S14b's health theorem).
- Solver numerics, stability beyond the proved linear cases, and the 3-D curl field (HLZ1) are not used.
- Scope of (d): the clock Lagrangian is the C5-type weak-field carrier with the covariant composite; form B's adopted
  action is (A) / v3s, whose record reduction (FLH1, JSS1: S = theta_t + theta_x^2/2 + Phi) has the same s_q = +1
  (M5 proves its theta equation is the continuity equation; the reduction itself is cited).

## Fixed paragraph

This is a closed implication chain, not a derivation of its premises. The vacuum postulate is equivalent to
kappa = 1/2. 5.41 and L* are measured. Rules 5 and 6 are inputs, and action (A) cannot produce rule 6's condition
(A5). kappa = 1/2, 5.41 and L* stay FITTED on the gate card. The gate card itself (data comparison) is outside the Lean.

## Reproduction

`bash build_closed.sh <temp dir>` (from anywhere): builds FPC1, FPC1_A1, FPC1_A2, FPC1_A5, FPC1_A6 and FPC1_CLOSED
oleans into the temp dir with LEAN_NUM_THREADS=2 (lean binary called directly, LEAN_PATH = temp dir + lake's path),
writes `fpc1_closed_axioms.out`, `fpc1_closed_premises.out`, and runs the twins into `fpc1_closed_mutate.out`.
No ChainCert, no bare Mathlib import, `lakefile.toml` untouched.

## Black-hole addendum A8 (2026-12-10)

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
Full text `RESULT_BH.md`; Lean `FPC1_BH.lean`; build `build_bh.sh`.

Master: `FPC1BH.closed_chain_bh P B : (T8Holds P ∧ ScreenHolds P ∧ ActionLawHolds P ∧ ClockHolds P ∧ KappaHolds P ∧
ScopeHolds) ∧ BHHolds P B`, with `BHHolds = FieldHolds ∧ HorizonHolds ∧ ClockBHHolds ∧ OpticsHolds ∧ FarHolds ∧
BHR1Holds ∧ BranchHolds`. `closed_chain` is reused unaltered for the first conjunct. Word: **BLACK-HOLE SECTOR ADDED
(CONDITIONAL)**.

Ledger of `FPC1BH.BHPremises P` (machine-derived: `fpc1_bh_premises.out`; 18 top-level + 2 nested = 20 fields):

| type | fields | n |
|---|---|---|
| PRINCIPLE | a0, Λ | 2 |
| RULE | q_one, falling | 2 |
| MEASURED | Mbh, G, mass_at | 3 |
| CITED STEP | j1, j1_law, fe; nested `StealthEqs`: hamiltonian, lapse | 5 |
| EXISTENCE / REGULARITY | Mbh_pos, Λ_nonneg, G_tie, a0_tie, Frad, Nlap, q, hp | 8 |

Totals of `ClosedPremises` + `BHPremises`: PRINCIPLE 17, RULE 4, MEASURED 11, CITED STEP 7, EXISTENCE / REGULARITY 63
(102 fields). Content in definitions, named so nothing is hidden: the clock norm `Qc` (BHS1's Q^2 = q^2 e^{-2A} -
h'^2 e^{-2B}), the charge flux `flux` (BHS1's dL/dh'), b^2 = r^2/e^{2A} (`bsq`), m = G M/c^2 (`mGeo`), the exterior
`Ext`; in B3 the stiffness and gradient parts of A6's N (`stiffN`, `lawN`, proved to sum to N), `Falling`, `Held`,
`LawOn`, `ColdAbsent`. Outside: the variation of (A) itself (sympy), uniqueness of the hole, the falling/held join
(OPEN), C != 0, strong-field perturbations, Lambda's tie to the background, all data rows and the gate card.

## Addenda A9 to A16 (2026-12-10)

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

- A9 (`FPC1_A9.lean`, `RESULT_A9.md`): **SPHERICAL EXISTENCE PROVED (for the stated class).** The static spherical
  solution of the action's EL is constructed from a continuous density with SuppAtZero (cold term absent only);
  uniqueness with equal central mass; `closedPremises_of_density_fp` builds A7's premises with mu_K := 0 (rule 6).
- A10 (`FPC1_A10.lean`, `RESULT_A10.md`): **CLOCK ON FRW DERIVED (minisuperspace).** From L = N a^3 f(tau'/N): charge
  a^3 n conserved, continuity, the record's f gives dust plus a stiff a^-6 part; the share is constant, its value is
  an initial condition.
- A11 (`FPC1_A11.lean`, `RESULT_A11.md`): **HELD-CLOCK CLASS STATEMENT PROVED. L1 PROVED (C1 = 13). L6 PROVED.** On a
  held clock the cold term is absent iff f' is flat on the spanned rate interval (quadratic: iff mu = 0).
- A12 (`FPC1_A12.lean`, `RESULT_A12.md`): **JEANS RELATION DERIVED (in A6's regime: chi not perturbed, its own
  equation not solved).** Growth iff s_q = +1; the rate halves at k = mu for every N0.
- A13 (`FPC1_A13.lean`, `RESULT_A13.md`): **BACKGROUND ON AN INTERVAL PROVED (with a matter witness); I1 PROVED.**
  A global `EinsteinFRW` has no positive matter density (`no_global_matter`); `EinsteinFRWOn I` and a dust + Lambda
  solution on (tb, inf).
- A14 (`FPC1_A14.lean`, `RESULT_A14.md`): **CLOCK ON FRW LOCALISED.** A10's results on an open preconnected time set.
- A15 (FS) (`FPC1_FS.lean`, `RESULT_FS.md`): **STATIC SECTOR REASSEMBLED (CONDITIONAL).** `StaticPremises` (45
  fields), the static conclusion for every background slot, the one-stiffness seam stated.
- A16 (FULL) (`FPC1_FULL.lean`, `RESULT_FULL.md`, `FULL_CHAIN.md`): **FULL CHAIN CLOSED (CONDITIONAL, with a matter
  witness).** One `FullPremises` (73 fields), one master `full_chain` (background on I built, the clock on it, the
  static sector, the seam at the background's stiffness, the Jeans relation, A7's scope block), a witness with matter
  and an explicit clock per footing; twins U-M1/M2/M3 fail.

The limit found in A7's background premise: `ClosedPremises.E : EinsteinFRW` asks for Einstein's equation at every
real time, and A13 (`no_global_matter`) proves every such solution has n(0) <= 0. Nothing proved in this document is
false, but for a universe with matter its premises cannot all be met. `FULL_CHAIN.md` (A16) supersedes this document
for a universe with matter: the background is on an open time interval, built from the premises, with a witness that
has positive matter density. A7's static conclusion is kept (`FPC1Full.full_extends_closed`).
