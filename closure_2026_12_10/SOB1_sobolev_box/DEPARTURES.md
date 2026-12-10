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
