# FROZEN_CRITERIA_K17 — full Lean certification of the K9 exact \(J_x\) moment integrals

Lane `deepseek_push/another_kappa_attempt`. This charter is committed **alone**, before any K17
script, Lean file, run or number. Information only; adopts nothing; changes no gate word;
**frozen v3s \(\kappa=1/2\) FITTED unchanged; footings never pooled**.

## Question

K9's exact full-\(J_x\) one-point law is
\[
p(y)=\frac{y^2(1+y)^3 e^{-3y}}{Z},\qquad y=R/a_0>0.
\]
`FullJxKappa.lean` certifies the algebraic square identity and the non-hit of \(1/2\) for
\(\kappa_{Jx}=8\sqrt{2461}/(435\sqrt\pi)\), but its header records that the measure-theoretic
evaluation of \(Z\), \(m_1=\langle y\rangle\), \(m_2=\langle y^2\rangle\) is analytic
(sympy/mpmath), not formalised in Lean. K17 closes that gap: prove the three exact integrals and
the two normalised moments in a new Lean library, with no new physics, no changed number and no
changed gate word.

## Frozen checks (Q0–Q6)

- **Q0 (exact sympy).** With exponent fixed at \(3\) and factor \((1+y)^3\),
  \[
  Z=\int_0^\infty y^2(1+y)^3e^{-3y}dy=\frac{184}{243},\quad
  I_1=\int_0^\infty y^3(1+y)^3e^{-3y}dy=\frac{290}{243},\quad
  I_2=\int_0^\infty y^4(1+y)^3e^{-3y}dy=\frac{1712}{729}.
  \]
  All values exact rationals; no floats in the accepted path.
- **Q1 (Lean library).** New 13th library `FullJxMomentsKappa` contains (at least) the three
  integral theorems `full_jx_Z_eq`, `full_jx_m1_raw_eq`, `full_jx_m2_raw_eq`, proving the
  integrals over `Set.Ioi 0` equal the rationals in Q0.
- **Q2 (Lean normalised moments).** The same library proves
  `full_jx_m1_eq : I_1 / Z = 145/92` and
  `full_jx_m2_eq : I_2 / Z = 214/69`.
- **Q3 (build and axioms).** `lake build FullJxMomentsKappa` exits 0; `lake env lean
  FullJxMomentsKappa.lean` exits 0; every `#print axioms` line is
  `[propext, Classical.choice, Quot.sound]`; `sorryAx` count is 0.
- **Q4 (capture).** A committed `FullJxMomentsKappa_axioms.out` (and build capture) records the
  theorem names and clean axioms; the lane script checks the names are present and totals become
  **82 captured theorems / 13 libraries** (77 + 5 new captured theorems).
- **Q5 (no number moved).** K9's \(\kappa_{Jx}\), K12/K13/K15 values and all existing theorem
  statements are unchanged. K17 only supplies the measure-theoretic evaluation of the K9
  integrals; it does not claim TVP-1 is derived or that \(1/2\) is attained.
- **Q6 (mutation, natural).** `KAPPA17_MUTATE=1` changes the K9 weight from \((1+y)^3\) to
  \((1+y)^2\) in the Python integration and checks; no check may be conditionally negated or
  overridden. Declared result: normal **6/6 PASS exit 0**; MUTATE **1/6**, exit 1 (the Lean
  capture check S5 survives; S1–S4 and S6 fail because the mutated integrals differ).

## Scope and wording

- The Lean library certifies the exact measure-theoretic integrals on `Ioi 0` using Mathlib's
  Gamma integral; the identification of these integrals with the K9 one-point law remains the
  K9 derivation (sympy/mpmath and the K9 note), stated with its existing scope.
- Canonical wording: **TVP COMPLETION: \(\kappa=1/2\) DERIVED given TVP-1, TVP-T and the TVP-3
  reading; frozen v3s: \(\kappa=1/2\) FITTED (unchanged); no v3s gate word moves; footings
  never pooled.**
- Deliverables: `FROZEN_CRITERIA_K17.md` (this file, alone first), `FullJxMomentsKappa.lean`,
  captures, `kappa17_full_jx_moments.py/.out/_MUTATE.out`, result JSONs, `K17_FULL_JX_MOMENTS.md`,
  README/build wiring, installed Lean copy and `lakefile.toml` entry. Verdict to be
  `FULL-JX-MOMENTS-LEAN-CERTIFIED`.
