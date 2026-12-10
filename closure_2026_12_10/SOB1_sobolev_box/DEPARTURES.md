# SOB1 departures from FROZEN_CRITERIA.md

- D1 (T7 form). The abstract existence theorem `exists_min` takes, as its convexity hypothesis, "a continuous-linear
  subgradient at every point" (`HasSubgrad`) instead of "convex and continuous". For the concrete functional the
  subgradient is proved (`Box.Phi0_subgrad`), so the statement for form B is unchanged. Weak lower semicontinuity is
  obtained from the subgradient inequality, not from Mazur's lemma.
- D2 (T10 hypotheses). `aqual_stationary_ELV1` takes rho continuous on all of R^d; ELV1 needs only continuity on the
  closure. It also takes g = 0, because ELV1's functional has no external-field offset. Both hypotheses are stronger
  than needed. Neither changes a word.
- D3 (MUTATE depth). Both mutants fail at their first tactic (`unfold Phi0` / `unfold Pf` no longer matches), so the
  twin pair shows only that the proof is tied to the profile. The substantive counter-examples are library theorems:
  `no_min_zero_profile` (profile 0 has no minimiser) and `flat_not_convex` + `flat_two_minimisers` (a flat,
  non-convex profile has two minimisers). Both are proved.
- D4 (T11). The Galerkin-to-continuum stretch goal was not attempted.
- D5 (B-T). `HField` assumes an explicit operator-norm bound Cb on Hinv(x). This follows from symmetry and the upper
  form bound, but is assumed here to keep the construction short.
- D6 (build flag). The brief's `-j 2` does not exist in lake 4.34. The build used LEAN_NUM_THREADS=2, as the criteria
  already said.

## Addendum A1

- D7 (M-W is a route control). The M-W mutant's statement (int a f = 0 for every continuous a, given f orthogonal to
  the sigma-modes) is true: `sigma_complete` gives f = 0. The twin fails, as frozen, because the proof needs the
  weight to lie in S_sigma and 1 does not (the mutant stops at `B.modeC sigma ?k = 1`). M-W shows that the weight
  carries the proof, not that the statement is false. M-K is the substantive pair: `mk_witness` proves its statement
  false.
- D8 (route versus the brief, not versus the criteria). The brief suggested the odd extension plus `fourierBasis` on
  AddCircle(2L) with a tensor or Fubini step. The frozen criteria (R1-R5) chose real Stone-Weierstrass instead, before
  any Lean. That is what was run. Nothing departs from the criteria.


## Addendum A2

- D9 (R1-T4 route). The C^2 proof does not form the second Frechet derivative of the series (a map into
  (R^d ->L R^d ->L R)). On the sup-norm domain, Mathlib's instance search for IsBoundedSMul / NormSMulClass on that
  nested operator space times out. Each first partial G_i = sum_k w_k d_i phi_k is shown C^1 instead, and
  dS = sum_i G_i proj_i. The statement is as frozen.
- D10 (R1-T2/T3 statements). T2's test-function clause carries the continuity of psi and of d_i d_j psi as explicit
  arguments, because the L^2 classes in the statement need them. Both follow from C^2. T3 holds for every real s, with
  no s >= 0 hypothesis. Both are within the frozen statements.
