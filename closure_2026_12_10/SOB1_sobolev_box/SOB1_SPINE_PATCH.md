# SOB1 patch for DRV1's spine (for DRV1 to apply; not applied by SOB1)

Origin: SOB1 (criteria 58408d4f18; result: see RESULT.md). Carl's decision (2026-12-10). Counts do not change: 26
PROVED, 2 POSTULATE, 1 FITTED, 5 OPEN. No row changes word. Two residuals narrow, and S10c-disc gains a note.

## A9 table, row S2b (stays OPEN)

Add to modules: `SOB1/Direct, Diag, Box, Space, Pointwise, Functional, Link`.

Replace the residual text with:
> continuum AQUAL on boxes PROVED except one lemma (SOB1): on any box Q, for every g in L^2(Q; R^d) and rho in
> L^2(Q), form B's functional has exactly one minimiser in H^1_0(Q) (sine-series H^1_0; `SOB1.Box.aqual_existsUnique`)
> and it satisfies the weak EL against all of H^1_0(Q) (`SOB1.Box.aqual_weak_EL`). Poincare (`SOB1.Box.poincare`) and
> Rellich (`SOB1.Box.rellich`) are proved. Remaining: (i) `test_mem_H10` (completeness of the Dirichlet sine system, so
> that ELV1's test functions lie in H^1_0(Q); with it, `SOB1.Box.aqual_stationary_ELV1` / `aqual_strong_ELV1` link to
> ELV1); (ii) regularity of the minimiser (C^1 / C^2); (iii) domains other than boxes, and R^3.

Theorems to cite: `SOB1.Box.aqual_exists`, `SOB1.Box.aqual_unique`, `SOB1.Box.aqual_existsUnique`,
`SOB1.Box.aqual_weak_EL`, `SOB1.Box.poincare`, `SOB1.Box.rellich`, `SOB1.Box.phi_orthonormal`,
`SOB1.Box.grad_orthonormal`, `SOB1.Box.Grad_hasSum`, `SOB1.Box.U_hasSum`, `SOB1.Box.aqual_stationary_ELV1`,
`SOB1.Box.aqual_strong_ELV1`; abstract: `SOB1.exists_min`, `SOB1.unique_min`, `SOB1.EL_of_min`, `SOB1.weak_extract`.

## A9 table, row S10c-disc (stays OPEN; residual text unchanged)

Append a note:
> SOB1 supplies the continuum target on boxes, `SOB1.Box.aqual_existsUnique`. Gamma-convergence of a variational lattice
> to it is not proved (SOB1 T11 was not attempted).

## A9 table, row S14b (stays OPEN)

Add to modules: `SOB1/Forms`. Replace "no Sobolev spaces with boundary conditions, closed forms or Friedrichs extension
in Mathlib" with:
> H-W, H-R, H-T NOT DISCHARGED. Box / Dirichlet / real analogues PROVED (SOB1): `SOB1.Box.bw_bounded`,
> `SOB1.Box.spectral_gap` (B-W); `SOB1.Box.bt_lower`, `bt_upper`, `bt_symm` (B-T: pointwise delta <= Hinv <= K^-1
> integrates to delta <= T <= K^-1); `SOB1.Box.br_existsUnique` (B-R, Lax-Milgram). G8b's statements need the
> graded spherical shell with a Neumann inner face, over complex scalars.

The other residuals in this row (KM1 sympy, C5 WKB) are unchanged.

## Axioms

All cited SOB1 theorems: [propext, Classical.choice, Quot.sound] (`closure_2026_12_10/SOB1_sobolev_box/sob1_axioms.out`,
48/48). Adding them to `drv1_cert_inventory` needs `import SOB1` in DRV1's axiom file. SOB1 imports DRV1.Lattice and
ELV1.Domain3; DRV1 does not import SOB1, so there is no cycle unless DRV1.Spine imports SOB1.

## Addendum A1 (SOB1 A1, criteria 10646a198e; for DRV1 to apply; not applied by SOB1)

`test_mem_H10` is PROVED (`SOB1.Box.test_mem_H10 : B.TestMemH10`, unconditional), via `SOB1.Box.sigma_complete`,
`SOB1.Box.phiB`, `SOB1.Box.chiB`. A9 final-table counts are unchanged: 26 PROVED, 2 POSTULATE, 1 FITTED, 5 OPEN.

### Main table, row S2b

Add to modules `SOB1/Complete, Bases, TestMem`. Add to theorems `SOB1.Box.sigma_complete`, `SOB1.Box.phiB`,
`SOB1.Box.chiB`, `SOB1.Box.test_mem_H10`, `SOB1.Box.aqual_stationary_ELV1'`, `SOB1.Box.aqual_strong_ELV1'`.
Word: **PROVED (PARTIAL: regularity of the minimiser; domains other than boxes, R^3 included)**. Append:
> (SOB1 + A1) Continuum existence on boxes: for every box Q, form B's AQUAL functional has exactly one minimiser in
> H^1_0(Q) (`aqual_existsUnique`) satisfying the weak EL (`aqual_weak_EL`). ELV1's test functions lie in H^1_0(Q)
> (`test_mem_H10`, by completeness of the Dirichlet sine system), so a minimiser with a C^1 representative is
> ELV1-stationary on Q (`aqual_stationary_ELV1'`), and one with a C^2 representative solves
> div(mu(|grad phi|/a0) grad phi) = 4 pi G rho at every point of Q (`aqual_strong_ELV1'`). Regularity is not proved.
> Named hypothesis (R-C1): a C^1 representative. Expected statement: interior C^{1,alpha} for rho bounded (the flux
> obeys 1 <= t g'/g <= 2 with g(t) = t^2/(1+t)). It is not in Mathlib. C^2 cannot be general (ELV1 N4).

### A9 final table, row S2b (stays OPEN)

Replace the residual with:
> regularity of the AQUAL minimiser (R-C1: C^1 representative; expected interior C^{1,alpha} for bounded rho, not in
> Mathlib), and domains other than boxes (R^3 included). Continuum existence, uniqueness, weak EL, Poincare,
> Rellich and the H^1_0 membership of ELV1's test functions are PROVED on boxes (SOB1 + A1).

### Axioms

`closure_2026_12_10/SOB1_sobolev_box/sob1_a1_axioms.out`: 25/25 cited declarations use [propext, Classical.choice,
Quot.sound]. Import graph is as before: SOB1 imports DRV1.Lattice and ELV1.Domain3, and no DRV1 module imports SOB1.


## Addendum A2, stage R1 (criteria 143194cf2b; for DRV1 to apply; not applied by SOB1)

R1 PROVED and R1-T5 PROVED: the linear (Newtonian, mu = 1) Dirichlet problem on boxes. Counts unchanged: 26 PROVED,
2 POSTULATE, 1 FITTED, 5 OPEN.

### Main table, row S2b

- Add to modules: `SOB1/Poisson, PoissonC2, Lattice`.
- Add to theorems: `SOB1.Box.poisson_existsUnique`, `SOB1.Box.poisson_H2`, `SOB1.Box.sine_shift`,
  `SOB1.Box.poisson_C2`, `SOB1.Box.abs_summable_of_sobolev`, `SOB1.Box.poisson_C2_of_sobolev`.
- Word unchanged: PROVED (PARTIAL: regularity of the minimiser; domains other than boxes).
- Append:
> (SOB1 A2 R1) Newtonian regime regularity on boxes: for the linear flux the weak solution is in H^2(Q) with
> ||D^2 u|| = ||Lap u|| (Miranda-Talenti), and for sine-scale H^s data with s > d/2 it is C^2 and solves
> Lap u = f at every point (`poisson_C2_of_sobolev`). R-C1 is closed for the linear flux. It stays open for the AQUAL
> flux (stages R2-R4).

### A9 final table, row S2b (stays OPEN)

- Residual text unchanged.
- Add: "R-C1 closed for the linear (Newtonian) flux on boxes (SOB1 A2 R1)".

### Axioms

`closure_2026_12_10/SOB1_sobolev_box/sob1_a2_r1_axioms.out`: 13/13 cited declarations use [propext, Classical.choice,
Quot.sound]. The import graph is unchanged: no DRV1 module imports SOB1.

## Addendum A2, stages R2-R4 (criteria 143194cf2b; for DRV1 to apply; not applied by SOB1)

Words: R2 PROVED; R3 PROVED (PARTIAL: R3-H); R4 PROVED (a.e. strong form; PARTIAL: R4-H). Counts unchanged:
26 PROVED, 2 POSTULATE, 1 FITTED, 5 OPEN.

### Main table, row S2b

- Add to modules: `SOB1/H1c, Flux, DQ, NirBase, Nirenberg, NirBound, H2loc`.
- Add to theorems:
  - `SOB1.Box.H1c_mem`, `SOB1.Box.Cut.nirenberg_bound`, `SOB1.Box.H2_loc`, `SOB1.eps_flux`;
  - `SOB1.formB_mon_delta`, `SOB1.formB_Df`, `SOB1.Box.formB_H2_loc_off_nulls`;
  - `SOB1.Box.flux_H1_loc`, `SOB1.Box.strong_EL_ae`, `SOB1.Box.formB_strong_EL_ae`.
- Word: PROVED (PARTIAL: regularity at field nulls (R3-H) and beyond a.e. (R4-H); domains other than boxes).
- Append:
> (SOB1 A2 R2-R4) Interior regularity of the AQUAL box minimiser off field nulls. Take an interior region with
> |grad u| >= delta > 0 a.e. There u is in H^2_loc, with Nirenberg's bound and the explicit constant at
> lambda = mu(delta/a0)/(4 pi G), Lambda = 2/(4 pi G). The flux mu(|grad u|/a0) grad u is in H^1_loc, and
> div(mu(|grad u|/a0) grad u) = 4 pi G rho holds almost everywhere. Residuals:
> - R3-H: a lower bound on |grad u| near the scorecard radii is assumed, not derived.
> - R4-H: C^{1,alpha} / C^2 (De Giorgi-Nash-Moser; Uhlenbeck / DiBenedetto / Lieberman).

### A9 final table, row S2b (stays OPEN)

- Residual text unchanged in substance. R-C1 (a C^1 representative) is not proved; it is the content of R4-H.
- Add: "off field nulls (|grad u| >= delta, R3-H assumed), the box minimiser is H^2_loc and satisfies the field
  equation a.e. (SOB1 A2 R2-R4)".

### Axioms

`closure_2026_12_10/SOB1_sobolev_box/sob1_a2_axioms.out`: 18/18 cited declarations use [propext, Classical.choice,
Quot.sound]. The import graph is unchanged: no DRV1 module imports SOB1.

## Addendum A3 (criteria 33bf06dd4d; for DRV1 to apply; not applied by SOB1)

Words:
- R3-H DISCHARGED for the a.e. strong form (data hypothesis rho in H^1_0(Q)).
- R4-H MODULO NAMED CLASSICAL THEOREM (Lieberman 1991, Thm 1.7).
- Non-box domains STILL OPEN.

### Main table, row S2b

- Add to modules: `SOB1/Coco, NirFlux, Lieberman`.
- Add to theorems: `SOB1.radial_coco`, `SOB1.formB_Df_coco`, `SOB1.Box.Cut.nirenberg_flux`,
  `SOB1.Box.strong_EL_ae_coco`, `SOB1.Box.formB_strong_EL_ae_data`, `SOB1.formB_lieberman_structure`,
  `SOB1.Box.formB_C1_of_lieberman`, `SOB1.Box.formB_classical_modulo_lieberman`.
- Word (proposed): PROVED MODULO NAMED CLASSICAL THEOREM on boxes (Lieberman 1991, Thm 1.7, stated as the Prop
  `SOB1.Box.LiebermanC1`; data: rho in H^1_0(Q), essentially bounded) (PARTIAL: domains other than boxes, R^3).
- Append:
> (SOB1 A3) On a box, form B's flux is co-coercive (L = 1/(4 pi G)). With rho in H^1_0(Q), the flux is H^1_loc and
> div(mu(|grad u|/a0) grad u) = 4 pi G rho a.e. on every interior region, nulls included: R3-H is not needed. Form B's
> profile meets Lieberman's structure conditions (delta = 1, g0 = 2). Given Lieberman's Thm 1.7 (the Prop
> `LiebermanC1`), the minimiser has a C^1 representative on every O with closure in Q, for essentially bounded rho.

### A9 final table, row S2b (stays OPEN)

- Residual text: replace "regularity (R-C1)" by "domains other than boxes (R^3); on boxes, C^1 modulo Lieberman 1991
  Thm 1.7 (Prop `LiebermanC1`), data rho in H^1_0 and essentially bounded".
- Counts unchanged unless DRV1 grades a box-only S2b.

### Row S14b

Unchanged by A3.

### Axioms

`sob1_a3_axioms.out`: 12/12 cited declarations use [propext, Classical.choice, Quot.sound]. Lieberman enters only as
a hypothesis of type `LiebermanC1`, never as an axiom. No DRV1 module imports SOB1.

## Addendum A4 (criteria 5b630bc96f; DRV1 row S14b; for DRV1 to apply; not applied by SOB1)

Words:
- (a) T^3, constant media: S14b PROVED ON T^3.
- (b) bounded domains: PROVED MODULO NAMED CLASSICAL THEOREM (Prop `SOB1.Torus.FormDomain`: the H^1_D form domain
  with the Poincare-Friedrichs inequality, Necas 1967 ch. 1; medium operator bound as a hypothesis).
- (c) R^3: OPEN for G8b's chain (no gap).

### Main table, row S14b

- Add to modules: `SOB1/Torus`.
- Add to theorems: `SOB1.Torus.km1_mode_T3`, `km1_forms_T3`, `host_mode_T3`, `torus_HW`, `torus_form_closed`,
  `torus_HR`, `AHinv_apply`, `torus_HT`, `g8b_chain_T3`, `chain_of_isometry`, `chain_modulo_formDomain`.
- Append:
> (SOB1 A4) On the 3-torus (complex scalars, modes m != 0), KM1's scalar sector is healthy mode by mode with the same
> A, B > 0 for every m. The reduced kinetic form is positive definite and the gradient form coercive with gap
> (2 pi/l)^2. HLT1's uniform-host chi is bounded below uniformly. G8b's H-W (Poincare, form identity, domain), closed
> form (lower semicontinuity), H-R (J J* = 1/|k|^2, unique weak solutions, A_H^-1 = J T^-1 J*) and H-T
> (delta <= T <= K^-1 for constant media) are proved, and `Cont_chain` holds on T^3. Beyond T^3 the chain follows
> from the Prop `FormDomain` (not an axiom) and the medium's operator bound.

### Final table, row S14b

- Residual text: replace "H-W, H-R, H-T NOT DISCHARGED" by "H-W, H-R, H-T DISCHARGED ON T^3 for constant media
  (complex scalars); on G8b's shell, modulo the H^1_D form domain (Prop `FormDomain`, Poincare-Friedrichs) and the
  pointwise-to-operator bound of the medium; R^3 open (no gap)". KM1's sympy derivation is unchanged.
- Word: stays OPEN unless DRV1 grades a T^3-only reading.

### Axioms

`sob1_a4_axioms.out`: 13/13 cited declarations use [propext, Classical.choice, Quot.sound]. `FormDomain` enters only
as a hypothesis. SOB1/Torus imports `DRV1.G8bChain`; no DRV1 module imports SOB1.

## Addendum A5 (criteria 672dab0e5b; DRV1 rows S2b / P2; for DRV1 to apply; not applied by SOB1)

Words:
- Exhaustion route to R^3 (box minimisers, uniform energy bound, deep-MOND tail): NO-GO (PROVED).
- S2b on R^3: OPEN.

### Main table, row S2b

- Add to modules: `SOB1/R3`.
- Add to theorems: `SOB1.R3.fB_bounds`, `SOB1.R3.tail_infinite_energy`, `SOB1.R3.unbounded_below`.
- Append:
> (SOB1 A5) On R^3, for a source of mass M > 0, form B's AQUAL energy is unbounded below on compactly supported
> trials (`unbounded_below`). A field with the deep-MOND tail |grad u| >= k/r has infinite energy
> (`tail_infinite_energy`). The R^3 problem is therefore not variational: exhaustion by box minimisers has no uniform
> energy bound, so P2 on R^3 needs a renormalised formulation. That formulation (monopole subtraction plus
> Browder-Minty on the homogeneous Orlicz-Sobolev space) is named and not formalised.

### Final table, row S2b

- Residual text: replace "domains other than boxes (R^3)" by "R^3: the variational route is NO-GO (energy unbounded
  below for M != 0, SOB1 A5); a renormalised solution theory (monopole split plus Browder-Minty) is not formalised".
- Word: stays OPEN.

### P2

- Note: P2's "decay at infinity" cannot be read as finite energy for M != 0. The deep-MOND tail has log-divergent
  energy.

### Axioms

`sob1_a5_axioms.out`: 6/6 cited declarations use [propext, Classical.choice, Quot.sound].

## Addendum A6 (criteria 0dca52ba9e; DRV1 rows S2b / P2; for DRV1 to apply; not applied by SOB1)

Words:
- Uniqueness on R^3: PROVED.
- S2b on R^3: OPEN (existence step; Prop `ExistsR3`).

### Main table, row S2b

- Add to modules: `SOB1/Unique`.
- Add to theorems: `SOB1.R3U.unique_R3`, `SOB1.R3U.formB_unique_R3`, `SOB1.R3U.existsUnique_modulo`.
- Append:
> (SOB1 A6) On R^3, two C^1 weak solutions of form B's field equation with the same source coincide when their
> difference tends to 0 at infinity and |w| |flux difference| = O(|x|^-(2+eps)) (`formB_unique_R3`). Given existence
> in the deep-MOND decay class (|u - uref| = O(1/r), flux difference = O(1/r^3); Prop `ExistsR3`, not proved), the
> solution in that class is unique (`existsUnique_modulo`).

### Final table, row S2b

- Residual: "R^3: uniqueness PROVED in the C^1 deep-MOND decay class (SOB1 A6); existence OPEN (variational route
  NO-GO, A5; monopole-subtracted coercivity fails, SPINE2)".
- Word: stays OPEN.

### P2

- Note: P2's "decay at infinity" is made precise by `InClass`. Uniqueness holds in that class.

### Axioms

`sob1_a6_axioms.out`: 7/7 cited declarations use [propext, Classical.choice, Quot.sound].

## Addendum A7 (criteria 871b9313dd; DRV1 row S2b; for DRV1 to apply; not applied by SOB1)

Words:
- S2b existence on R^3: OPEN (function-space step).
- Neon N1: CONFIRMED (with 1/4). N2: REFUTED for form B. N3: REFUTED near the origin.
- SPINE3 `strong_monotone`: true, not sharp (sharp modulus |q|^3).

### Main table, row S2b

- Add to modules: `SOB1/Renorm`.
- Add to theorems: `SOB1.RN.radial_identity`, `SOB1.RN.formB_lower`, `SOB1.RN.hardy_1d`,
  `SOB1.RN.coercive_integral`.
- Append:
> (SOB1 A7) Renormalised route: form B's renormalised operator is coercive pointwise with modulus
> (1/2) min((|grad Phi_0| + |grad v|)/(8 a0), 1/2) |grad v|^2. That is cubic at small gradient and quadratic at
> large, so the space is fB's Orlicz-Sobolev space, not Neon's |grad u|^3 space. Phi_0's weight vanishes at the
> origin. The l = 0 Hardy inequality (constant 4) and the S^2 gap are proved. Existence needs W as a reflexive
> Banach space carrying the operator and the source bound (absent from Mathlib), then Browder-Minty (Zeidler II/B
> Thm 26.A, UNREAD).

### Final table, row S2b

- Residual: "R^3: uniqueness PROVED (A6); existence OPEN at the function-space step (A7); the coercivity and the
  1-D / spherical inequalities PROVED; Browder-Minty named, unread".
- Word: stays OPEN.

### Axioms

`sob1_a7_axioms.out`: 14/14 cited declarations use [propext, Classical.choice, Quot.sound].

## Addendum A8 (criteria 3c80328202; DRV1 row S2b; for DRV1 to apply; not applied by SOB1)

Word: S2b existence on R^3 OPEN. Open steps:
- the 3-D uniform bound;
- the H^1_loc glue between boxes;
- the A6 decay class.

### Main table, row S2b

- Add to modules: `SOB1/Exhaust`.
- Add to theorems: `SOB1.EX.box_step`, `SOB1.EX.uniform_bound_radial`, `SOB1.EX.minty_trick`,
  `SOB1.EX.shift_coco`.
- Append:
> (SOB1 A8) Renormalised box exhaustion. The box problems with background grad Phi_0 are solved (SOB1's functional
> takes any background). The l = 0 model of the uniform bound holds with a constant independent of the box. Minty's
> trick and the shifted flux's co-coercivity and strict monotonicity hold. Compactness on a box is already proved.
> Open: the 3-D uniform bound (spherical decomposition), the H^1_loc glue (H^1(Q) without a trace condition;
> restriction and cutoff maps), and the pointwise deep-MOND decay needed for A6's uniqueness class.

### Final table, row S2b

- Residual: "R^3: uniqueness PROVED (A6); existence OPEN; steps proved: box step, l = 0 uniform bound, Minty (A8);
  open: 3-D bound, H^1_loc glue, decay class".
- Word: stays OPEN.

### Axioms

`sob1_a8_axioms.out`: 8/8 cited declarations use [propext, Classical.choice, Quot.sound].

## Addendum A9 (criteria 978c54f234; DRV1 row S2b; for DRV1 to apply; not applied by SOB1)

Word: GLUING PROVED / 3-D BOUND PROVED, then S2b EXISTENCE (weak, local) MODULO PoincareWirtinger. The decay step
stays OPEN as `DeepMONDDecay`.

### Main table, row S2b

- Add to modules: `SOB1/Glue`, `SOB1/Glue2`.
- Add to theorems: `SOB1.GL.exists_weak_local`, `SOB1.GL.Data.energy_le`, `SOB1.GL.bound3`,
  `SOB1.GL.cutoff_mem`, `SOB1.GL.Lim.minty_cube`, `SOB1.GL.witness`.
- Append:
> (SOB1 A9) The box solutions glue into a weak solution on R^d of the renormalised flux-form equation. G is in
> L^2_loc, there is a potential on every cube, and the equation holds for all C^1 compactly supported tests. The
> proof assumes one classical inequality, Poincare-Wirtinger on a cube (Prop `PoincareWirtinger`; Evans 5.8.1
> Thm 1, UNREAD). The uniform bound holds in any dimension without harmonics: energy <= int |R|^2/w, finite with
> the monopole matched. Open: the decay class for A6's uniqueness (`DeepMONDDecay`), and C^1 regularity of this
> G (A3's Lieberman Prop).

### Final table, row S2b

- Proposed residual: "R^3: uniqueness PROVED (A6); existence (weak, local) MODULO PoincareWirtinger (A9); open:
  DeepMONDDecay (A6 class), C^1 of the weak solution".
- Word: left to DRV1's grading. SOB1 proposes OPEN for the full S2b, because the solution is not yet shown to lie in
  A6's class.

### Axioms

`sob1_a9_axioms.out`: 26/26 cited declarations use [propext, Classical.choice, Quot.sound].
