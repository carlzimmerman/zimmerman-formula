# BHS1 addendum A4 — the reduced field equations of the stealth hole in Lean (frozen criteria)

Committed ALONE, before any A4 script, Lean module or number. Carl's decision (2026-12-10): open addendum A4 to BHS1
(chain closure for DRV1 row S18). Information only: adopts nothing, changes no gate word, edits no DRV1 file (an S18
patch is written instead). kappa = 1/2, 5.41 and L* stay POSTULATE-FITTED. Footings never pooled. Cold dark energy is
a gravitating field component.

## 1. Target

S18's OPEN reason: "the reduced EL of (A) on the static spherical ansatz is a sympy step with no named postulate".
A4 proves in Lean that the reduced Euler-Lagrange equations hold for Schwarzschild-de Sitter on the
Painleve-Gullstrand clock (Q = 1, A = 0, P = 0, charge 0), for every gamma_L >= 0, every Lambda >= 0, every M > 0,
every K > 0, every mu_K, and every W, F with W(0) = W'(0) = 0, F(0) = F'(0) = 0 (raw and blend; A3), on any radius with
f(r) = 1 - 2M/r - Lambda r^2/3 > 0.

## 2. Route

**R2, with R1's part done.**
- The covariant-to-reduced step (restricting (A) to the static spherical ansatz, and Palais symmetric criticality:
  critical points of the reduced action are solutions of the full field equations within the ansatz) cannot be done in
  Lean: Mathlib has no pseudo-Riemannian curvature. It is stated as ONE named premise `PalaisStaticSpherical`. Its
  content: the field equations of (A) on the ansatz are the EL equations of the explicit 1-D Lagrangian below.
- Everything from the reduced Lagrangian onward is proved in Lean:
  - the jet identity that removes R's second derivatives (r^2 e^{A+B} R = L1 + dX/dr with explicit X; a total
    derivative has identically zero EL: proved for the specific X by computing its EL, or by the standard lemma if
    cheap);
  - the EL expressions are defined from genuine derivatives (`HasDerivAt`/`deriv`) of the Lean-defined Lagrangian in
    each slot;
  - all four EL equations (A, B, H, p) vanish on the background.
- Reduced Lagrangian (BHS1 ansatz, A3's fields, q = 1): ell = L1/(4K) - r^2 e^{A+B} Lambda/(2K) + r^2 e^{A+B}
  [mu_K^2 (Q-1)^2/(2K) + p sigma - W(p) - gamma_L F(Pi)], Q = sqrt(e^{-2A} - H^2 e^{-2B}), sigma and Pi as A3
  (sympy-printed jet forms, transcribed).
- Proof plan: the clock sector's slot derivatives all vanish on the background (p = p' = 0 kills the p sigma, W and F
  terms in every non-p slot; the p and p' slots use sigma_0 = 0, W'(0) = F'(0) = 0; (Q-1)^2 has zero derivative at
  Q = 1). Then only the GR + Lambda part remains, whose EL at SdS is an explicit calculus identity.

## 3. Checks and controls

- **K0 (term by term):** sympy prints its reduced Lagrangian (with L1), sigma, Pi and the four background EL expressions.
  A Python transcription of the Lean definitions is evaluated against sympy at random jets (40 digits). The Lean
  theorem's partial-derivative formulas are compared with sympy's.
- **MUTATE:** Lean twin `BHS1_A4_MUTATE.lean`: (M-a) F(0) = c != 0 must not give EL_A = 0; (M-b) a wrong f (e.g.
  Lambda r^2/2 in place of Lambda r^2/3) must not give EL_A = EL_B = 0. Both must fail to compile (exit 1).
- Standard axioms only, zero sorry; peak RSS <= 6 GB.

## 4. Side item (the gap A3 left)

A2's Lambda-branch numbers with gamma_L kept. In the law region (Pi <= 0, F' = 0), the held relation and Gauss
(g = g_N + K P) are local, so m(r) there is A2's. The stiffness moves only the switch radius r_sw, where F' reaches 0
(r_sw >= r_pk). Junctions need r_j >= max(r_pk, r_sw); m(r_j) and E_inf are unchanged for those. Compute r_sw for the
Sun (both footings, L* = 25 pc, adopted blend) with LSB1's solver plus the cosmic tidal term if it adapts cheaply.
Otherwise report the bound and the word NOT COMPUTED.

## 5. Words

- **S18 REDUCTION PROVED** (no premise beyond Mathlib: not expected) / **PROVED MODULO NAMED POSTULATE (Palais)** /
  **NOT DONE**.
- Side item: NUMBERS UNCHANGED (window edge r_sw, value) / CHANGED / NOT COMPUTED.

## 6. By-hand guess (before any code)

- **PROVED MODULO NAMED POSTULATE (Palais).** L1 = 2 e^{A+B} [1 - e^{-2B} (1 + 2 r A')]-type up to the normalisation sympy
  fixes; X = -2 r^2 e^{A-B} A'. On SdS: e^{A+B} = 1, e^{-2B} = e^{2A} = f, and the GR EL equations reduce to
  (r f)' = 1 - Lambda r^2. That is the polynomial identity BHS1's `hamiltonian` already holds, plus its derivative.
- Clock sector: zero in every slot; the only background fact used is sigma_0 = 0 (from Q_0 = 1).
- Side item: r_sw - r_pk small against r_pk for the Sun (r_pk ~ 82-90 pc >> L*), so the window's lower edge moves
  little: NUMBERS UNCHANGED within a few per cent.
