# FPC1 addendum A8 ("BH") — frozen criteria: the black-hole sector added to the closed chain

Lane FPC1, 2026-12-10. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* stay FITTED. Footings never pooled. The cold component is cold dark energy.
Written and committed alone, before any Lean file, number or output of this addendum.

## Question
Can BHS1's static spherical hole (Schwarzschild-de Sitter, clock on Painleve-Gullstrand free-fall time, Q = 1, law
sector P = 0, cold term and charge 0) and BHR1's relations be added to `FPC1Closed.closed_chain` as ONE new master
theorem that extends it without altering it, with every black-hole premise a typed, named field?

## Targets (file `FPC1_BH.lean`, namespace `FPC1BH`, imports FPC1_CLOSED, A6 / A5 through it, BHS1, BHR1)
- B1 `structure BHPremises (P : ClosedPremises)`: every black-hole premise as a field typed PRINCIPLE / RULE /
  MEASURED / CITED STEP / EXISTENCE-REGULARITY. The sympy-only content of BHS1 (reduced field equations of action (A)
  in the metric functions and the tilted clock; SdS + Painleve clock solves them, residuals proportional to J'(0)) is a
  CITED STEP field with its exact content, never hidden in a definition. The hole's a0 and G tied to P's by fields.
- B2 `closed_chain_bh P B : (closed_chain's whole conclusion) ∧ BHHolds P B`. BHHolds: Killing horizon
  (f = 1 - 2M/r - Lambda r^2/3; r = 2M at Lambda = 0); photon sphere 3M, b_c = 3 sqrt 3 M, shift 0 against
  Schwarzschild; u_t never 0 on the free-fall clock; sound horizon f = 1 - c_s^2 (r = 2M/c_s^2 at Lambda = 0);
  G M / r_M^2 = a0 at P's a0, with a0 on P's footing (never pooled); BHR1's Q = sigma^4/(G M a0) = (r_M/r_infl)^2 and
  the low-sigma factor 1/(1 + a0 R_e/(2 sigma^2)), as algebra. BHS1 / BHR1 theorems imported where they compile
  unedited into the scratch directory; otherwise restated with attribution (a departure).
- B3 clock branches from A6's definitions, covariant composite (s_t, s_q) = (-1, +1):
  (falling) psi = 0 identically (xi_t = Phi + xi_x^2/2) => for every mu_K: stiffness part of N = 0, psi_x = 0, dust
  free fall v_t + v v_x = -Phi_x; (standing) xi_x = 0, xi_t = -C => psi = Phi + C, v = 0, stiffness part
  -mu_K^2 (Phi + C)/K; (no third option) a static (falling or held) clock with the law on and the cold term absent
  forces mu_K = 0; A5's `L5_cold_iff_muK_zero` re-exported.
- B4 one joint witness of ClosedPremises and BHPremises per footing (extending `closed_consistent`).
- B5 MUTATE twins under `mutate/`, each must FAIL on the planted claim (not on an import): B-M1 photon sphere at 2M;
  B-M2 falling clock with a non-zero stiffness charge at mu_K != 0; B-M3 the master without the cited field-equation
  premise but with the horizon conclusions. Output `fpc1_bh_mutate.out`.
- `#print axioms` of every declaration -> `fpc1_bh_axioms.out` (propext, Classical.choice, Quot.sound only; sorryAx =
  NOT PROVED; no sorry / axiom / native_decide). `#print BHPremises` -> `fpc1_bh_premises.out`; the markdown ledger
  lists exactly those fields by type.

## The word (frozen)
**BLACK-HOLE SECTOR ADDED (CONDITIONAL)** iff B1-B5 all hold with standard axioms and 0 sorryAx. Otherwise
**NOT ADDED**, naming the missing item; a partial (e.g. B3 proved, B2 only restated) is reported as partial with its
exact content.

Fixed paragraph, in the result either way: the hole is Schwarzschild-de Sitter on the falling clock by a cited (sympy)
reduction, not by a Lean derivation of the field equations; on that clock the law is off; how the falling clock near
the hole joins the held clock where the law acts is OPEN (BHS1, and the same missing piece as the held clock of the
post-Newtonian lane); the black-hole data rows are consistency rows with no form-B-only signal, and BHR1's low-sigma
row stays in tension as that lane graded it; kappa = 1/2, 5.41 and L* stay FITTED; the data comparison is outside the
Lean.

Build: lean binary directly, LEAN_PATH = scratch + lake's path, LEAN_NUM_THREADS=2, no ChainCert, no bare Mathlib,
lakefile.toml and every existing lane / BHS1 / BHR1 file untouched (`build_bh.sh`).
