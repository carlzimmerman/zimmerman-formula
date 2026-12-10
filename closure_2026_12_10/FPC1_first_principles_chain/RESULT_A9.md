# FPC1 addendum A9 ("EX") — the static spherical solution constructed from the density: RESULT

Lane FPC1, 2026-12-10. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* stay FITTED. No footing is pooled (the witness is per footing). The cold component is cold
dark energy. Criteria: `FROZEN_CRITERIA_A9.md` (committed alone first). Lean: `FPC1_A9.lean` (namespace `FPC1A9`).

## The word

**SPHERICAL EXISTENCE PROVED (for the stated class).** E1, E2, E3, E5 hold (E4 too, with a named extra hypothesis);
59 declarations, axioms propext / Classical.choice / Quot.sound only, 0 sorryAx, no `sorry` / `axiom` /
`native_decide` (`fpc1_a9_axioms.out`); the three twins fail on their planted claims (`fpc1_a9_mutate.out`).
Scope: existence in spherical symmetry with the cold term absent ONLY. Existence without symmetry (the 3-D continuum
problem, DRV1 S2b) stays OPEN in the spine's table and is not touched. Nothing here says the cold term is absent in
nature: mu_K = 0 is rule 6, an input.

## What is proved

- E1 `E1_inversion` (a0 > 0, gN >= 0): `root a0 gN = (gN + sqrt(gN^2 + 4 a0 gN))/2` is >= 0, solves
  g^2/(a0 + g) = gN, and every g >= 0 solving it equals it; `E1_existsUnique`. `root_eq_nuB` (gN > 0): root =
  nuB(gN/a0) gN, through FPC1 `T1_cap_iff_law` and `T1_cap_nu` (T1 reused). `rootMinus_neg`: the other root is < 0.
- E2 (rho continuous, rho >= 0 on [0, inf), K > 0, a0 > 0, every r > 0). M(r) = M0 + int_0^r 4 pi s^2 rho,
  gN = (K/(4 pi)) M/r^2, g = root(gN), phi(r) = int_1^r g. `Menc_hasDeriv` M' = 4 pi r^2 rho; `phiOf_hasDeriv`
  phi' = g; `E2_aqual` A5's own `AQUALsph a0 K rho phi r`; `E2_EL` A5's own `ELsph a0 K 0 C Lambda rho phi r = 0` for
  every C, Lambda. `E2_construction` restates these at M0 = 0, K = 4 pi G, with M written as the integral. The EL
  expression is A5's definition (built from `deriv` of L_static), not a new one.
- E3 `sphOf A hμ ρ hc hnn M0 hM0 hpos : SphData A` fills A5's ten fields (phi, rho, M, gN, EL_zero, g_pos, g_diff,
  newton, mass, reg; `newton` and `reg` hold identically). `sph_exists` (the target): for `A.μK = 0`,
  `Continuous ρ`, `∀ s, 0 ≤ s → 0 ≤ ρ s`, `SuppAtZero ρ` there is `S : SphData A` with `S.ρ = ρ` on r > 0 and
  `ColdTermAbsent A S.φ (Ioi 0)`. `sph_exists_M0`: the same with a central mass M0 >= 0 and (M0 > 0 or `SuppAtZero`).
- The added hypothesis `SuppAtZero ρ := ∀ r > 0, ∃ s ∈ (0, r), 0 < ρ s` (positive enclosed mass at every r > 0). It
  is NECESSARY AND SUFFICIENT for g > 0 in the construction without a central mass (`Menc_pos_iff`, `gpos_iff_supp`).
  It is not necessary for existence of some SphData: a central point mass M0 > 0 replaces it (`sph_exists_M0`). And
  `M_pos_of_sph`: every SphData with the cold term absent has M > 0 on r > 0 (so positivity of M is forced, not free).
  `sph_exists_needs_muK_zero`: mu_K = 0 is necessary for the conclusion (A5 `L5_cold_iff_muK_zero`).
- E4 `E4_unique`: two SphData of one A, the same rho on r > 0, both `ColdTermAbsent`, AND the same central mass
  (`Tendsto (S1.M - S2.M) (𝓝[>] 0) (𝓝 0)`) have the same `deriv φ` on r > 0 (A5's `reg` enters through `L5_link`).
  The extra hypothesis is necessary: `E4_needs_central_mass` (rho = 1, M0 = 0 vs M0 = 1, different g at r = 1).
- E5 `closedPremises_of_density` builds a `FPC1Closed.ClosedPremises` from FP, E, A with its two ties and `A.μK = 0`,
  a density with E3's hypotheses, dΦ with P12 stated for the constructed field, m, clock; `closedPremises_of_density_fp`
  builds A itself (`Aof FP C Λ`: a0 := FP.a0, K := 4 pi G, mu_K := 0), so both ties are `rfl`.
  `closed_chain_of_density(_fp)`: the master's whole conclusion (T8Holds ∧ ScreenHolds ∧ ActionLawHolds ∧ ClockHolds ∧
  KappaHolds ∧ ScopeHolds) for the built premises, with S.ρ = rho, S.φ = phi, S.M = M. Witness: `one_in_class`
  (rho = 1) and `closed_of_density_consistent f` (per footing; placeholder numbers, not data).

## MUTATE twins (`fpc1_a9_mutate.out`, all exit 1)

- E-M1: the construction (rho = 1) claimed to solve A5's EL with mu_K = 1 at r = 2: the goal left is phi(2) = 0
  (false: phi(2) = int_1^2 g > 0).
- E-M2: the other root claimed >= 0 and a solution: the non-negativity step fails (`linarith`); the solution part is
  true (a0 + g > 0 there), so only the sign is wrong, as expected.
- E-M3: E2's M' and phi' claimed with no continuity hypothesis, generally and for the step density 1_[1, inf) at
  r = 1: `fun_prop` cannot supply `Continuous ρ`.

## What this replaces in the premise ledger (CLOSED_CHAIN.md, 82 fields)

- Replaced by theorems: `S` (10 nested EXISTENCE / REGULARITY / PRINCIPLE-as-equation fields: φ, ρ, M, gN, EL_zero,
  g_pos, g_diff, newton, mass, reg), `M_pos`, `ρ_nonneg`; `cold` (RULE) becomes a consequence of `A.μK = 0`.
- In their place: one density rho with three hypotheses (`Continuous ρ`, rho >= 0 on [0, inf), `SuppAtZero ρ`) and
  the RULE `A.μK = 0` (rule 6, still an input; in the `_fp` form it is the value written into `Aof`).
- With `_fp`: also `A` (8 nested fields), `a0_tie`, `K_tie` are constructed; only the two free parameters C, Lambda of
  L_static remain (they do not enter the EL once mu_K = 0).
- Unchanged: `noSlip` (CITED STEP P12, now about the constructed field), `dΦ`, m, clock, FirstPrinciples, E.

## Departures

1. A central point mass M0 >= 0 is a parameter of the construction; the target's M(r) = int_0^r is M0 = 0 and every
   target theorem (E2_construction, sph_exists, E5) is stated at M0 = 0. M0 > 0 is used for `sph_exists_M0` and the
   E4 counterexample.
2. The added hypothesis is `SuppAtZero` (named above, necessity proved for the construction at M0 = 0).
3. Non-negativity of rho is asked only on [0, inf) (weaker than the brief's rho >= 0 everywhere).
4. E4 needs equal central mass; stated as a hypothesis and shown necessary by a counterexample.
5. E-M3: for phi' alone, continuity of rho is more than needed (local integrability makes M, hence g, continuous);
   continuity is what the FTC step for M' = 4 pi r^2 rho (the `mass` field) and `g_diff` use. The twin's M' claim is
   false at the step density at r = 1 (left derivative 0, right 4 pi); its falsity is not formalised.
6. The witness (rho = 1) has unbounded mass at large r; it shows the hypotheses are satisfiable, not a physical galaxy.

## Reproduction

`bash build_a9.sh <temp dir>`: rebuilds FPC1, FPC1_A1, FPC1_A2, FPC1_A5, FPC1_A6, FPC1_CLOSED and FPC1_A9 from source
into the temp dir (LEAN_NUM_THREADS=2, lean binary called directly), writes `fpc1_a9_axioms.out` and runs the twins
into `fpc1_a9_mutate.out`. No ChainCert, no bare Mathlib import, `lakefile.toml` and all existing files untouched.
