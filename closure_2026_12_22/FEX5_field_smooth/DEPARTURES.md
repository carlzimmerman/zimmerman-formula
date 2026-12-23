# FEX5: departures from the frozen page

1. No frozen statement was changed; the two targets are FEX4's, word for word. FEX4_Statement.lean still says of `InteriorC1` "NOT PROVED anywhere in this repository"; that was true when it was frozen and is no longer true.
2. `FEX5.secondDerivatives` takes a second part (`SmoothPair`) as a hypothesis besides the algebra. In FEX5_Main.lean both are filled in by their proofs.
3. The proof of the sphere inequality gives the constant 1/2; it is stated, as frozen, with 289/400. That nothing below 1/2 works is known by hand (a coordinate function), not proved in Lean.
4. Two proofs differ from PROOF.md in method: the C^1 potential comes from uniform convergence of the mollified potentials, not from integrals along rays; the second derivatives are tested with test functions only.
5. PROOF.md has no section for the parts F1, F3 and F5 (approximation by smooth fields, the inequality on balls, the passage to weak derivatives). The Lean files are complete; the paper page is not.
6. FROZEN_CRITERIA.md reports 0.52 as the largest ratio seen in a random test of the flux inequality. That search was poor: the reviewer found a linear field that reaches 2/3, checked again by hand. The proved bound (17/20, and about 0.707 from the proof) is above both. Do not quote 0.52.
7. FEX5_Sharp.lean, FEX5_twins.lean and FEX5_Review.lean were added after the freeze. They are extra and carry no weight for the targets. The review corrected comments in the first two and in FEX5_Main.lean, and the wording of RESULT.md (eleven points, all taken in).
8. Two lemmas of FEX5_L3.lean raise Lean's time limit (maxHeartbeats). That changes no logic.
9. Another lane on the same gap (OPR1, a reduction to a published theorem) was stopped by its own session when this one started. Nothing of it was used.
