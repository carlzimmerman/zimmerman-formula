# SOB1 addendum A2 result: regularity of the box minimiser (staged)

Carl's decision (2026-12-10). Criteria `FROZEN_CRITERIA_A2.md` (committed alone before any A2 Lean, 143194cf2b).
Information only: adopts nothing, changes no gate word, edits no DRV1 / ELV1 / ELV2 file. kappa = 1/2, X = 5.41 and
L* stay FITTED. Each stage lands on its own. This file grows by stage.

## Stage R1: linear (Newtonian) model, spectral

### Verdict

- **R1 PROVED** (T1-T4 all close). **R1-T5 PROVED** on its own word, so no lattice-sum lemma is left missing.
  Lean, zero sorry, standard axioms only (13/13 in `sob1_a2_r1_axioms.out`). Modules: `SOB1/Poisson.lean`,
  `SOB1/PoissonC2.lean`, `SOB1/Lattice.lean`. Build: `lake build SOB1` exit 0, peak RSS 3.07 GB
  (`sob1_a2_r1_build.out`).
  - T1 `SOB1.Box.poisson_existsUnique`: for f in L^2(Q) there is exactly one a in H^1_0(Q) with
    <Grad a, Grad b> = -<f, U b> for all b. It is `poissonSol f`, with a_k = -c_k(f)/sqrt(lambda_k).
  - T2 `SOB1.Box.poisson_H2` (with `poisson_D2` and `miranda_talenti`): for every pair (i, j) there is
    D2_ij in L^2(Q), the sum over k of c_k(u) d_i d_j phi_k. It satisfies int u d_i d_j psi = int D2_ij psi for every
    C^2 test function psi with compact support in Q, and sum_{i,j} ||D2_ij||^2 = ||f||^2. So u is in H^2(Q), with
    ||D^2 u|| = ||Lap u|| exactly (Miranda-Talenti on the box).
  - T3 `SOB1.Box.sine_shift`: sum lambda^s c_k(f)^2 < infinity implies sum lambda^(s+2) c_k(u)^2 < infinity, for every
    real s. This is the sine-scale H^s -> H^(s+2) shift. The frozen s >= 0 is not needed.
  - T4 `SOB1.Box.poisson_C2`: if sum |c_k(f)| < infinity, there are u~ in C^2(R^d) and a continuous f~ such that:
    - u~ = u and f~ = f a.e. on Q;
    - u~ = 0 on every face;
    - sum_i d_i d_i u~ = f~ at every point.

    This is a classical solution. The series and its first two derivatives converge uniformly (`Ser_contDiff`,
    `Ser_lap`).
  - T5 `SOB1.Box.abs_summable_of_sobolev` (with `lattice_summable` and `SOB1.summable_pi_prod`):
    - For s > d/2, sum_k lambda_k^(-s) < infinity.
    - Hence sum lambda^s c_k(f)^2 < infinity implies sum |c_k(f)| < infinity.
    - End to end, `poisson_C2_of_sobolev`: sine-scale H^s data with s > d/2 give the C^2 classical solution of T4.
- **MUTATE M-T: AS PREDICTED** (`sob1_a2_mutate.out`). Control exit 0. The mutant, with the H^2 identity's weight
  lambda_k^2 replaced by lambda_k, exits 1.
- **What R1 closes.** It closes the Newtonian regime. For the linear flux (mu = 1, i.e. |grad u| >> a0 everywhere), the
  box solution is H^2, satisfies the field equation pointwise a.e., and is C^2 classical for smooth enough data. It does
  not touch the AQUAL minimiser's own regularity (R2-R4). The S2b counts are unchanged.

### Route

- **Spectral setting.** a_k = -c_k(f)/sqrt(lambda_k) solves the weak problem termwise (`poisson_weak`, via
  `lp.hasSum_inner`). Uniqueness follows from the Grad isometry.
- **Second derivatives.** d_j d_i phi_k = sc_k(i,j) F^{ij}_k (`pdi_pdi_phi`). Here F^{ij} = phi when i = j, and
  otherwise the mixed product: cosine in coordinates i and j, sine elsewhere. Each family {F^{ij}_k}_k is orthonormal
  (`FL_orthonormal`), and sum_{i,j} sc_k(i,j)^2 = lambda_k^2 (`sum_sc_sq`).
- **Weak derivative.** Two integrations by parts per mode (`ibp_slot`, from ELV1's `ibpU`), then series against the
  test function.
- **C^2 series.**
  - Uniform bounds: |phi_k| <= C, |d phi_k| <= sqrt(lambda_k) C, |d d phi_k| <= lambda_k C.
  - Mathlib's `hasFDerivAt_tsum` / `continuous_tsum` are applied to S and to each partial series G_i separately. This
    avoids the second Frechet derivative: on the sup-norm domain, Mathlib's instance search for the nested operator
    space times out (D9).
- **Lattice sum.**
  - lambda_k >= (pi/Ls)^2 kk_m^2 for every m, so lambda^(-s) = prod_m lambda^(-s/d) <= C prod_m kk_m^(-2s/d).
  - The right side is a product of p-series with p = 2s/d > 1, summable by induction on the dimension
    (`summable_pi_prod`, via `Fin.consEquiv`).
  - Finally |c| <= (lambda^s c^2 + lambda^(-s))/2.

## Stages R2, R3, R4: the AQUAL flux, interior H^2 and the a.e. strong form

### Verdict

- **R2 PROVED** (T0-T3 all close). **R3 PROVED (PARTIAL: R3-H).** **R4 PROVED (a.e. strong form; PARTIAL: R4-H).**
  - Lean, zero sorry, standard axioms only: 18/18 in `sob1_a2_axioms.out`.
  - New modules: `SOB1/H1c, Flux, DQ, NirBase, Nirenberg, NirBound, H2loc` (2175 lines).
  - Build: `lake build SOB1` exit 0 with all seven new modules recompiled, peak RSS 3.11 GB (`sob1_a2_r2r4_build.out`).
- **What the three stages close together.** SOB1's box minimiser (form B, g = 0, rho in L^2(Q)) satisfies the field
  equation div(mu(|grad u|/a0) grad u) = 4 pi G rho almost everywhere. This holds on every interior region where
  |grad u| >= delta > 0 a.e. (`formB_strong_EL_ae`). There grad u is in H^1_loc, i.e. u is in H^2_loc
  (`formB_H2_loc_off_nulls`), and the flux mu(|grad u|/a0) grad u is in H^1_loc. Two things stay open:
  - Field nulls: R3-H, the lower bound on |grad u| is assumed, not derived.
  - Classical regularity: R4-H, C^{1,alpha} / C^2.

### R2: uniformly elliptic flux (abstract A with (Lip) Lambda and (Mon_S) lambda > 0)

- **T0 `SOB1.Box.H1c_mem`.** Let w be in L^2(Q) with a weak gradient H in L^2(Q; R^d) against every C^1 function on
  R^d, and let both vanish outside Q. Then w = U b and H = Grad b for one b in V (via the chi bases of A1).
- **T1 `SOB1.Box.Cut.nirenberg_bound`.** The statement:

      int eta^2 |D_h Grad a|^2 <= ((2 Lambda N ||Grad a|| + ||rho||)/lambda)^2 + 4 N ||rho|| ||Grad a|| / lambda

  This is the frozen constant, uniform in h. Route:
  - `v_rel` / `w_rel`: v = eta^2 D_h u has weak gradient eta^2 D_h G + 2 eta D_h u grad eta, and w = D_{-h} v has
    weak gradient D_{-h} of that.
  - `v_mem` / `w_mem`: by T0, both are in V.
  - `energy_id`: testing the weak equation with w and summing by parts gives int <D_h A(G), Grad v> = int rho w.
  - `lower_pt`: monotonicity at x and x + h e_l (both in W, Grad a in S a.e.) plus the Lipschitz bound give
    lambda X^2 - 2 Lambda N X Y <= int <D_h A, Grad v>.
  - Cauchy-Schwarz gives int rho w <= ||rho|| ||w||.
  - `w_sq_bound`: ||w|| <= ||Grad v||, by the difference-quotient lemma `dq_bound` on b1.
  - `Vv_sq_le`: ||Grad v|| <= X + 2 N Y.
  - `Y_bound`: Y <= ||Grad a||, by `dq_bound` on a.
  - Algebra: X^2 <= P X + R gives X^2 <= P^2 + 2R.
- **T2 `SOB1.Box.H2_loc`.** For a cut-off family (eta C^1, 0 <= eta <= 1, compact support, margin 2 h0 inside W in
  every coordinate direction): every component i of Grad a has, in every direction l, a weak derivative H in L^2(R^d).
  The relation holds against every C^1 test supported in {eta >= 1/2}, with int H^2 <= 4 x (the T1 constant).
  Route (D12): duality, not weak compactness.
  - `dq_limit`: by dominated convergence along h_k = h0/(k+2), the T1 bound gives
    |int G_i d_l psi| <= 2 sqrt(T1 constant) ||psi||_2.
  - `riesz_weak`: Hahn-Banach on the test subspace of L^2(R^d), then Riesz, gives H.
- **T3 `SOB1.eps_flux`.** A_eps(w) = (mu(|w|/a0) + eps) w has (Lip) 2 + eps and (Mon) eps on R^d. So T1 and T2 hold for
  the eps-regularised equation with no condition on Grad a.
- **M-lam: AS PREDICTED** (`sob1_a2_mutate.out`). The `nirenberg_bound` twin with 0 < lambda weakened to 0 <= lambda
  exits 1, at the division by lambda. The control exits 0. M-T was re-run, also AS PREDICTED.

### R3: form B's degeneracy

- **T1 `SOB1.formB_mon_delta`, with `SOB1.formB_Df`.** Form B's flux mu(|w|/a0) w has (Lip) 2 and (Mon) mu(delta/a0)
  on {|w| >= delta}, via <a(|p|)p - a(|q|)q, p - q> >= min(a(|p|), a(|q|)) |p - q|^2 for a nondecreasing.
  SOB1's flux K.Df = (1/(4 pi G)) mu(|w|/a0) w therefore has Lambda = 2/(4 pi G) and
  lambda = mu(delta/a0)/(4 pi G).
- **T2 `SOB1.Box.formB_H2_loc_off_nulls`.** This is R2-T2 applied to SOB1's box minimiser:
  - g = 0, any rho in L^2(Q);
  - the weak EL is A1's `aqual_weak_EL`, via `formB_weak`;
  - wherever |Grad a| >= delta a.e. on W, with the constants above.
- **Named residual R3-H.** The lower bound |grad u| >= delta near the scorecard radii is a hypothesis on the solution,
  not derived. ELV1 A2's null result does not supply it, as frozen.

### R4: toward the strong form

- **T1 `SOB1.Box.strong_EL_ae`, with `flux_H1_loc`.**
  - Under R2's hypotheses, every component of A(Grad a) has, in every direction, a weak derivative in L^2 against tests
    in {eta >= 1/2}. The bound is |D_h A(G)| <= Lambda |D_h G| on supp eta, the same duality route, and no chain rule.
  - The weak divergence sum_l d_l A_l(Grad a) equals rho a.e. on the open set {eta > 1/2}. The proof uses A1's
    `test_mem_H10` for the tests and Mathlib's `IsOpen.ae_eq_zero_of_integral_contDiff_smul_eq_zero`.
  - Form B off nulls, `formB_strong_EL_ae`: div(mu(|grad u|/a0) grad u) = 4 pi G rho a.e. on {eta > 1/2}. This is the
    strong field equation that the scorecard's lattice approximates.
- **Named residual R4-H.** C^{1,alpha} / C^2 regularity, not attempted. It would need De Giorgi-Nash-Moser for the
  differentiated equation, or Uhlenbeck / DiBenedetto / Lieberman for the degenerate p-type flux.

### What this changes and what it does not

- Row S2b's residual "regularity of the minimiser" narrows. Off field nulls (|grad u| >= delta), the minimiser is
  H^2_loc and satisfies the field equation a.e. What stays open is the behaviour at nulls (R3-H) and anything beyond
  a.e. (R4-H).
- The A9 final row S2b stays OPEN. Counts unchanged: 26 PROVED, 2 POSTULATE, 1 FITTED, 5 OPEN.
- No DRV1 / ELV1 / ELV2 file is edited. kappa = 1/2, X = 5.41 and L* stay FITTED.
