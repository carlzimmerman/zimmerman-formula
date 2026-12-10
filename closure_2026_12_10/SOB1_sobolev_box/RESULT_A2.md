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
