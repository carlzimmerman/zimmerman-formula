# FEX5 RESULT: PROVED in Lean, with no cited theorem. Under the law's equation the field of an isolated body, round or not, is continuous and the gradient of a once continuously differentiable potential at every point, and there is only one, if the body's density is continuous and ends somewhere

2026-12-22. Information only: adopts nothing, moves no gate word, edits no word of the derivation spine. kappa = 1/2, 5.41 and L* are FITTED. The statements hold for every G > 0 and a0 > 0, so for both footings alike.
Statements, paper proof and pass criteria were committed alone before any proof (3e05d41f01). `DEPARTURES.md` lists what changed after that.
"Body" on this page always means: a density of matter that is continuous, nowhere negative, and zero outside some ball. "Isolated" means: the field differs from a round lump's field of the same mass by a finite energy; nothing else pulls from far away.

## 1. In plain words

The lane before this one (FEX1 to FEX4) proved that an isolated body has exactly one field on all of space. One thing was missing for bodies that are not round: that the field has a definite value at every point and changes continuously from point to point. It was carried as a named assumption, a classical theorem that is not in Lean's library.
**It is now proved, and that assumption is gone.**

- **Every solution on all of space is smooth,** not only the isolated one: if the matter is continuous and ends somewhere, a weak solution of the law's equation with a potential has a version of that potential with one continuous derivative (`FEX5.interiorC1`, the statement of FEX4 word for word).
- **An isolated body has exactly one continuous field,** and it is the gradient of such a potential at every point (`FEX5.oneSmoothField`; with G and a0 written out, `FEX5.physical`). Without the condition far away this is false, and Lean proves that too (`Rev.no_unique_without_far`).
- **Two continuous derivatives are not to be had in general.** For a round smooth body with matter at its centre the field is continuous but not differentiable at the centre, so its potential is not C^2 (`FEX5.Sh.no_C2_potential`).

## 2. Why the proof is short

The usual proof needs a large theory for equations with rough coefficients. This law has a property that avoids it. Differentiate |g| g/(a0+|g|): the stiffness along the field is (2a0+|g|)/(a0+|g|) times the stiffness across it, never more than twice, also where the field gets small and both go to zero.
So the right unknown is the flux V = |g| g/(a0+|g|), not the field. Its divergence is the matter density, which is bounded, and its curl is small against its whole derivative. An identity for tr(DV)^2, together with an inequality on spheres, then shows that the square of the derivative of V, summed over a small ball of radius r, is at most a constant times r^(9/8), in every place. More than r^1 is needed for continuity, so V is continuous, and the field is read back from V.
The pointwise inequality used here fails at a stiffness ratio of four (`FEX5.Tw.ratio_needed`). That is a limit of this inequality; it does not say that smoothness fails there.

## 3. The theorems

| theorem | says | word |
|---|---|---|
| `FEX5.interiorC1` | every weak solution on all of space, with continuous matter of compact support, has a C^1 potential whose gradient is the field | PROVED |
| `FEX5.oneSmoothField`, `FEX5.physical` | exactly one continuous field for an isolated body, at every point the gradient of a C^1 potential | PROVED |
| `FEX5.fluxDecay_all` | around every point the flux settles to a constant faster than the radius | PROVED |
| `FEX5.sphereGap` | the inequality on spheres (stated with 289/400; its proof gives 1/2) | PROVED |
| `FEX5.Sh.not_C2`, `FEX5.Sh.no_C2_potential` | for a round smooth body with matter at its centre the field is not differentiable there | PROVED |

About 4,500 lines. Lean accepts all of them with its three standard axioms (propext, Classical.choice, Quot.sound), no `sorry`, no hypothesis beyond those in the statements. `build.sh` compiles the whole chain again from source (`compile.txt`).

A reader who wrote none of the proofs reviewed them (`FEX5_Review.lean`): restated both targets from scratch with the library's own notions, G and a0 written out, and derived them; derived two honest consequences (potential and field are bounded on every ball, up to volume zero; for a round smooth body this field is FEX4's law at every point); and proved false two statements that must be false.

Four altered statements are refused by Lean (`compile_MUTATE.txt`). A refusal alone shows only that the statement is a different one, so each was also checked to be false: two derivatives instead of one (`Rev.mutant2_false`), a stiffness ratio of four (`FEX5.Tw.ratio_needed`); by hand only, any potential without the equation (u = |x|, first coordinate) and the flux inequality with 1/2 (the field (x, -y, 0) reaches 2/3).

## 4. What was there before

- On paper this smoothness is classical (Ural'tseva, Uhlenbeck, Tolksdorf, DiBenedetto, Lewis, Evans; Lieberman 1991 for this generality). The use of a small spread of stiffness goes back to Cordes and has been used for close relatives of this equation (arXiv:1710.07506). Square-integrable derivatives of the flux: Cianchi and Maz'ya 2018. We have seen abstracts and search summaries of these, not the proofs. **No new mathematics is claimed.**
- In Lean: the linear theory with rough coefficients has been formalised elsewhere (arXiv:2604.05984, arXiv:2609.32561). Not used here. Three web searches showed no earlier machine check of this kind of smoothness for an equation that loses its stiffness; that is not a survey.

## 5. What it does not show

- That the law is right. It shows that the law's equation is a sound one for such bodies.
- Any gate, kappa, a0, L*, 5.41, light, growth of structure, moving bodies, orbits, rule 6's edge, the cold component.
- Matter with a jump, a sharp edge, no end, or infinite density: even balls, thin discs, exponential discs, point masses.
- The equation at every point: it holds against test functions. Solutions on a bounded region only are not covered.
- Several bodies are covered only if all of them are in the one density. A pull from far outside is excluded by "isolated"; only `interiorC1` reaches such solutions.
- How fast the field falls off, flat rotation curves, V^4 = G M a0, the Newtonian limit, a Holder exponent, the square-root growth at a centre: none is a theorem here.

**Later the same day** `../FEX6_every_shape/RESULT.md` proved, for every bounded body, the parts of this list on jumps and sharp edges, the flat rotation curve and V^4 = G M a0. The rest of the list stands.

## 6. What it means for the derivation chain

Row S2b of the spine (DRV1) asks for existence, uniqueness and smoothness of the field on all of space. All three now have Lean proofs with no cited theorem, uniqueness in the finite-energy class. Whether the row's word changes is DRV1's grading (`FEX5_SPINE_PATCH.md`). The other open rows, S12d, S14b and S18, are untouched, so **the spine as a whole is not closed.**
