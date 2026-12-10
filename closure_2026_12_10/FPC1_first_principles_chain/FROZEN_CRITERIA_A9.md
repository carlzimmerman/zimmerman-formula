# FPC1 addendum A9 ("EX") — the static spherical solution constructed from the density (FROZEN CRITERIA)

Lane FPC1, addendum A9, 2026-12-10. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate
word. kappa = 1/2, 5.41 and L* stay FITTED. No footing is used. The cold component is cold dark energy. Committed
alone, before `FPC1_A9.lean` exists.

## Question

`FPC1Closed.ClosedPremises` takes the static spherical solution as EXISTENCE premises (`S : SphData A`, 10 fields;
`M_pos`; `ρ_nonneg`). With the cold term absent (mu_K = 0), can the solution be CONSTRUCTED from the density by two
quadratures and one algebraic inversion, so that the existence premise becomes a theorem for a stated class of rho?

## Targets (`FPC1_A9.lean`, namespace `FPC1A9`; each PROVED / PROVED (PARTIAL) with the hypothesis / NOT PROVED)

- E1 inversion: a0 > 0, gN >= 0: g^2/(a0 + g) = gN has exactly one root g >= 0, g = (gN + sqrt(gN^2 + 4 a0 gN))/2;
  for gN > 0 it equals nuB(gN/a0) gN (DRV1 `nuB`; FPC1 T1 reused where it fits).
- E2 construction: rho continuous, rho >= 0 on [0, inf). M(r) = int_0^r 4 pi s^2 rho, gN = (K/(4 pi)) M/r^2,
  g = E1's root of gN, phi(r) = int_1^r g. For r > 0: M' = 4 pi r^2 rho; phi' = g; A5's own `AQUALsph a0 K rho phi r`
  and A5's own `ELsph a0 K 0 C Lambda rho phi r = 0` (every C, Lambda). The EL expression is A5's, never redefined.
- E3 structure: for `A : ActionStatic` with `A.μK = 0`, A5's `SphData A` built exactly as A5 defines it, and
  `sph_exists : ∃ S : SphData A, (∀ r, 0 < r → S.ρ r = ρ r) ∧ ColdTermAbsent A S.φ (Ioi 0)`. If a field (expected:
  `g_pos`, needing positive enclosed mass at every r > 0) fails for general rho, the weakest explicit hypothesis is
  added, named, and its necessity stated (proved where possible).
- E4 (optional) uniqueness of `deriv φ` on r > 0 for two `SphData` of one A with the same rho and `ColdTermAbsent`,
  under A5's regularity field; any extra hypothesis named, with a counterexample if it is needed. Skipped if it does
  not go through in reasonable time (said so).
- E5 `closedPremises_of_density`: a `FPC1Closed.ClosedPremises` from everything except `S`, `M_pos`, `ρ_nonneg`, with
  a density in E3's class instead (ties a0 and K = 4 pi G met by construction; mu_K = 0 forced, cf.
  `ND_premises_muK_zero`); `closed_chain_of_density` = the master's whole conclusion for it; one explicit witness
  density (e.g. rho = 1) satisfying the hypotheses.

`#print axioms` of every declaration -> `fpc1_a9_axioms.out`: only propext, Classical.choice, Quot.sound; sorryAx =
NOT PROVED; no `sorry`, `axiom`, `native_decide`. Imports: lane oleans and targeted Mathlib only; never ChainCert or
bare Mathlib; LEAN_NUM_THREADS=2; `build_a9.sh <temp dir>` rebuilds from source.

## MUTATE (`mutate/FPC1_A9_MUTATE_M1..M3.lean`, each must FAIL on the planted claim; `fpc1_a9_mutate.out`)

- E-M1: the same construction claimed to solve A5's EL with mu_K != 0.
- E-M2: the other root (gN - sqrt(gN^2 + 4 a0 gN))/2 claimed non-negative and a solution for gN > 0.
- E-M3: E2's derivative of phi (and M) claimed without continuity of rho.

## The word

SPHERICAL EXISTENCE PROVED (for the stated class) iff E1, E2, E3, E5 hold with standard axioms, 0 sorryAx, twins
failing. PARTIAL with the exact list otherwise. The result says: existence in spherical symmetry with the cold term
absent only; existence without symmetry (the 3-D continuum problem, DRV1 S2b) stays OPEN in the spine's table and is
not touched; nothing here says the cold term is absent in nature (rule 6 is an input).
