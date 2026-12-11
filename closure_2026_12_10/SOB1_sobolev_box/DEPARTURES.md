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
- D11 (R2-T1 hypotheses, weaker than frozen). The frozen T1 asked that every point within distance 2 h0 of supp eta
  lie in an open W. The Lean statement (`Cut`) asks only that y + s e_l lie in W for y in supp eta and |s| <= 2|h|,
  along the single direction l. It also allows W to be any subset of Q. Both hypotheses are implied by the frozen
  ones, so the theorem proved is at least as strong.
- D12 (R2-T2 form and route). "Grad a is in H^2_loc(W)" is stated per cut-off family `CutFam`:
  - eta is C^1 with compact support, 0 <= eta <= 1, with a margin 2 h0 inside W in every coordinate direction.
  - Each component and direction of Grad a has a weak derivative in L^2(R^d) against all C^1 tests supported in
    {eta >= 1/2}, with an explicit bound.

  Every point of the interior of W has such an eta, e.g. a ContDiffBump on a ball, but that existence step is not built
  in Lean here. The route is duality (Hahn-Banach + Riesz in L^2(R^d), `riesz_weak`) rather than the weak-compactness
  extraction the plan mentioned. The criteria do not fix the route.
- D13 (R4-T1 form). The weak divergence identity is proved a.e. on the open set {eta > 1/2} of each cut-off family,
  with rho zero-extended. The sign follows the weak form int <A, grad b> + <rho, b> = 0, giving
  sum_l d_l A_l = rho. For form B this is div(mu grad u) = 4 pi G rho. The flux's weak derivatives come from its own
  difference quotients (|D_h A(G)| <= Lambda |D_h G|), with no Lipschitz chain rule.
- D14 (build record). `sob1_a2_r2r4_build.out` is a rebuild of SOB1 after the seven new modules' build traces were
  removed. This forces their recompilation; the earlier modules are reused.

## Addendum A3

- D15 (N1 data hypothesis). The discharge of R3-H assumes rho = U r for some r in V (rho in H^1_0(Q)). The frozen
  criteria name this hypothesis in the word. It is used only to sum the rho term by parts.
- D16 (M-rad is shallow). The M-rad mutant fails at its first use of the dropped hypothesis `hmono` (unknown
  identifier). Its statement is false: a(t) = -1 gives A(w) = -w, for which ||p - q||^2 <= -||p - q||^2 fails. That
  witness is not built in Lean. M-coco fails in the energy step, and M-g0 at the bound itself, whose statement is
  false as t -> 0.
- D17 (Lieberman's Prop). `LiebermanC1` asks for a C^1 representative only, which is weaker than Thm 1.7's
  C^{1,alpha}_loc. It quantifies over weak solutions on the whole box, restricted to O with closure in Q. Lieberman's
  theorem is local, so that restriction is within it.

## Addendum A4

- D18 (criteria wording). FROZEN_CRITERIA_A4.md says that the `SOB1` library "globs" its modules. In fact the
  library root `SOB1.lean` imports them, and A4 appended `import SOB1.Torus` there. The lakefile was not edited.
- D19 (shallow mutants). All three twins fail at elaboration, not at a deep step:
  - M-gap and M-ghost fail at the first use of the changed hypothesis (type mismatch);
  - M-HT fails at the bound (type mismatch).
  Each mutated statement is false: m = 0 gives lamT = 0; delta 1 <= T <= (delta/2) 1 is impossible on a non-zero space;
  A < 0 for -2/3 < eps < 0 (`DRV1.ghost_if_eps_neg`).
- D20 (scope of `FormDomain`). The frozen text names the domain together with its Dirichlet boundary part. The Prop
  takes Omega and the Poincare constant C_P only: the Dirichlet part enters through C_P, and no trace is encoded. The
  medium's operator bound (H-T in operator form) is a separate hypothesis of `chain_modulo_formDomain`, as frozen.
- D21 (HLT1 direction factor). `host_mode_T3` takes HLT1's directional q as a number with a lower bound q_min > 0.
  It does not re-derive q from the uniaxial H.

## Addendum A5

- D22 (trial regularity). T3 formalises three properties of the trial: compact support, an integrable energy
  density, and its gradient off two spheres (which have measure zero, `Measure.addHaar_sphere`). It does not
  formalise that the trial is Lipschitz (slope <= lambda/R0), nor that it is in H^1_0 of a box containing its support.
  So step (1)'s failure, "box minima -> -inf", is stated in words from T3 (criteria T4, as frozen).
- D23 (source hypotheses). `unbounded_below` assumes rho = 0 outside the ball and int rho = M > 0. It needs no
  separate integrability hypothesis, because a non-integrable rho has Bochner integral 0, not M > 0. No sign
  condition on rho is assumed.
- D24 (tail radius). T2 uses R1 = max(R0, k/a0), where the field is in the deep regime (k/(a0 r) <= 1). The
  statement holds for every field bounded below by k/|x|, so no upper bound on the field is assumed.

## Addendum A6

- D25 (regularity class). U2 is stated for C^1 solutions with classical gradients, not for H^1_loc weak solutions.
  On boxes, C^1 interior regularity of form B's minimiser holds modulo Lieberman 1991 (A3). On R^3 that regularity is
  assumed, not derived.
- D26 (decay class). The criteria fixed U4's class only as "w-type decay against a reference". The concrete orders
  in `InClass` (K/|x| on the potential, K/|x|^3 on the flux difference) were chosen when the Lean was written. They
  are the deep-MOND orders by heuristic; no theorem derives them.
- D27 (twins). M-lim and M-strict remove a hypothesis, so their mutants fail on an unknown identifier. Beyond the
  criteria, `mlim_witness` and `mstrict_witness` prove both mutated statements false (A = 0, rho = 0; u = 1;
  u = a bump). M-eps fails at `tendsto_rpow_neg_atTop` (type mismatch, needs eps > 0). The truth of the eps = 0
  statement is not claimed.
- D28 (imports). `SOB1/Unique.lean` imports SOB1.R3 and SOB1.Coco. The library root `SOB1.lean` gains
  `import SOB1.Unique`. The lakefile is not edited.

## Addendum A7

- D29 (named theorem). `BrowderMinty` includes separability. That is how Zeidler's Theorem 26.A is recalled; the
  general reflexive case follows in the literature. The locator is UNREAD. The Prop is defined, not used, and not
  assumed anywhere.
- D30 (S^2 step). `sphere_gap` is the eigenvalue arithmetic only. The expansion of L^2(S^2) in spherical harmonics,
  and the identity int |grad_S v|^2 = sum l(l+1)|c_lm|^2, are not formalised.
- D31 (radial reduction). The map from the 3-D weighted norm to `hardy_1d`'s 1-D inequality (t = ln(r/R0),
  int |grad v|^2 r^-1 dx -> int (d_t v)^2 dt dω) is by hand, not formalised. `hardy_1d` is stated on [0, T] with
  weight (1 + t)^-2.
- D32 (integrability). `coercive_integral` assumes both integrands are integrable.
- D33 (numerics). Neon's intermediate integral claim is checked numerically only: minimum 0.1623 over 1e5 random
  draws plus a collinear scan.
- D34 (gap back to A6). A Browder-Minty solution would be W-weak. A6's uniqueness needs C^1 solutions in
  `InClass`, and neither bridge is proved.

## Addendum A8

- D35 (step 1 data). `box_step` takes g in L^2(Q; R^d) and rho in L^2(Q). Building grad Phi_0 restricted to Q_n as
  an element of B.Y is immediate (bounded and continuous) but is not written out.
- D36 (renormalisation). On a box, the renormalised functional differs from SOB1's `Saq` by the constant
  int_Q P(g) and an integration by parts of <Df(g), grad u> into rho_0. This step is by hand.
- D37 (model scope). `uniform_bound_radial` is the l = 0 radial model with a quadratic modulus (the far-field
  weight). The 3-D statement also needs the cubic / quadratic gradient term and the l >= 1 modes. Those are not
  assembled (A7 D30, D31).
- D38 (Minty). The hypotheses of `minty_trick` in the PDE application (strong L^2 convergence by Rellich, the
  limsup from the equation, localisation by cutoffs) are not verified. They need step 3's glue.
- D39 (no Prop). The criteria asked for ONE named compactness Prop. Compactness on H^1_0(Q) is already a theorem
  (`rellich`), and what is missing is infrastructure (H^1(Q) without a trace condition, restriction and cutoff maps),
  not a theorem. So no Prop is defined. Rellich-Kondrachov's locator is noted as UNREAD.

## Addendum A9

- D40 (module split). The criteria named `SOB1/Glue.lean`. B1-B5, G1-G4, L1 and `weak_extract_H` are there.
  The assembly (Data, Lim, Strong, `minty_weighted`, `exists_strong`, `exists_weak_local`, the two named Props and
  `witness`) is in `SOB1/Glue2.lean`, in the same namespace `SOB1.GL`.
- D41 (flux-form source). The Lean data are g (continuous) and R in L^2 on every cube, with the flux-form
  equation. The scalar density and R = F - kappa gB(grad Phi_0), div F = rho, are by hand, not in Lean.
- D42 (cubes). The exhaustion uses open sup-norm balls Om k of radius k + 1. Box k is (0, 2(k+1))^d shifted by
  (k+1, ..., k+1), so it covers Om k.
- D43 (no diagonal). One weighted global weak extraction replaces the diagonal subsequence. Strong convergence is
  taken per cube along a further subsequence. G is the same on every cube. The potential and its gauge constants
  are per cube.
- D44 (Minty form). L1 `minty_local` is proved as frozen (general measure, Lp). The assembly uses the integral
  form `Data.minty_weighted`, since G is only L^2_loc. L1 is not used in the assembly.
- D45 (G2). `IsH1.mono` restricts the predicate. `H1sub` is the closed subspace for each Omega. No restriction
  operator between the `H1sub` spaces is written.
- D46 (hypotheses of L2). The theorem assumes w > 0 a.e. (g != 0 a.e.) and int |R|^2/w < infinity, as in B2.
  Its conclusion gives one potential per cube. `DeepMONDDecay` is stated and assumed nowhere.
- D47 (beside the frozen list). `witness` (non-vacuity of the hypotheses, non-zero source) and the extra twin M-pw
  were added at the result.
- D48 (twin script). In the first twin run, M-hardy's control failed because the block cutter took the following
  `section` line. The cutter now stops at `section`, and all six twins were re-run. The reported run is the second
  one.
