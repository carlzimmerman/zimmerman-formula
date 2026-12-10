# SOB1 addendum A2: frozen criteria (regularity: from the weak minimiser toward the pointwise field equation)

Carl's decision (2026-12-10). Written and committed alone before any A2 Lean. Information only: adopts nothing, changes
no gate word, edits no DRV1 / ELV1 / ELV2 file. kappa = 1/2, X = 5.41 and L* stay FITTED.

Notation: SOB1's box Q, V = H^1_0(Q) in gradient coordinates, `U`, `Grad`, the sine basis `phiB`, lambda_k, and
c_k(f) = <phi_k, f>. A **test function on an open set W** is C^1 with compact support inside W. A **weak derivative**
of F in L^2 in direction l on W is a g in L^2 with int F d_l psi = - int g psi for every test function psi on W.
**H^2(W')** for an L^2 field G (the gradient) means that every component G_i has a weak derivative in L^2(W') in every
direction. **H^2_loc(W)** means H^2(W') for every open W' whose closure is a compact subset of W. Stages land
separately; each has its own word.

## R1. Linear model (spectral; the Newtonian regime)

- R1-T1 `poisson_existsUnique`: for f in L^2(Q) there is exactly one a in V with <Grad a, Grad b> = -<f, U b> for
  every b in V (the weak Dirichlet problem Lap u = f, u = U a), given by a_k = -c_k(f)/sqrt(lambda_k).
- R1-T2 `poisson_H2` (Miranda-Talenti identity on the box): for that u, every pair (i, j) has an L^2 function D2_ij
  (the sum of c_k(u) d_i d_j phi_k) with int u d_i d_j psi = int D2_ij psi for every C^2 test function psi on Q, and
  sum_{i,j} ||D2_ij||^2 = ||f||^2. So u is in H^2(Q), with ||D^2 u|| = ||Lap u||.
- R1-T3 `sine_shift`: for s >= 0, if sum_k lambda_k^s c_k(f)^2 < infinity then sum_k lambda_k^(s+2) c_k(u)^2 < infinity
  (sine-scale H^s -> H^(s+2)).
- R1-T4 `poisson_C2`: if sum_k |c_k(f)| < infinity, there is u~ in C^2(R^d) with u~ = u a.e. on Q, u~ = 0 on every
  face, and sum_i d_i d_i u~ = f~ at every point, where f~ = sum_k c_k(f) phi_k is continuous and f~ = f a.e. on Q.
- R1-T5 `abs_summable_of_sobolev` (attempted, separate word): if s > d/2 and sum_k lambda_k^s c_k(f)^2 < infinity,
  then sum_k |c_k(f)| < infinity.
Word: **R1 PROVED** if T1-T4 close. T5 is PROVED or PARTIAL on its own, with the missing lattice-sum lemma named if it
fails.

## R2. Uniformly elliptic flux: interior H^2 by Nirenberg's difference quotients

Abstract setting. A flux A : R^d -> R^d, a set S of R^d, constants Lambda >= 0 and lambda > 0, with:
- (Lip) ||A p - A q|| <= Lambda ||p - q|| for all p, q;
- (Mon_S) <A p - A q, p - q> >= lambda ||p - q||^2 for all p, q in S.
A **weak solution** is an a in V and a rho in L^2(Q) with int <A(Grad a), Grad b> + <rho, U b> = 0 for every b in V.
Open W in Q with Grad a in S a.e. on W. D_h F(x) = (F(x + h e_l) - F(x))/h.
- R2-T0 `H1c_mem` (support lemma, generalising A1-T3): if w in L^2(Q) has a weak gradient H in L^2(Q; R^d) against test
  functions on Q, and w and H vanish a.e. outside a compact subset of Q, then w = U b and H = Grad b for one b in V.
- R2-T1 `nirenberg_bound`: for eta C^1, 0 <= eta <= 1, compact support in W, N = sup |grad eta|, a direction l, and
  0 < |h| < h0 (h0 > 0 such that every point within distance 2 h0 of supp eta lies in W):
  int eta^2 |D_h Grad a|^2 <= ((2 Lambda N ||Grad a|| + ||rho||)/lambda)^2 + 4 N ||rho|| ||Grad a|| / lambda.
- R2-T2 `H2_loc`: under the same hypotheses, Grad a is in H^2_loc(W).
- R2-T3 `eps_flux`: A_eps(w) = (mu(|w|/a0) + eps) w satisfies (Lip) with Lambda = 2 + eps and (Mon_S) with S = R^d and
  lambda = eps. So R2-T1 and R2-T2 hold for every weak solution of the eps-regularised equation.
Word: **R2 PROVED** if T0-T3 close. Otherwise PARTIAL, with the failing step named.

## R3. Form B's degeneracy (mu -> 0 at field nulls and in the deep regime)

- R3-T1 `formB_mon_delta`: form B's flux A(w) = mu(|w|/a0) w satisfies (Lip) with Lambda = 2 and (Mon_S) on
  S_delta = {|w| >= delta}, with lambda = mu(delta/a0) > 0, for every delta > 0. The inequality used is
  <a(|p|) p - a(|q|) q, p - q> >= min(a(|p|), a(|q|)) |p - q|^2 for a nondecreasing.
- R3-T2 `formB_H2_loc_off_nulls`: SOB1's box minimiser (g = 0, rho in L^2(Q)) is in H^2_loc(W) on every open W in Q
  where |Grad a| >= delta a.e. (with the constant of R2-T1 at lambda = mu(delta/a0)/(4 pi G), Lambda = 2/(4 pi G)).
- Named residual R3-H: the lower bound |grad u| >= delta near the scorecard radii (SPARC radii, the HUD graded radius,
  the MW at 1.1 kpc) is a hypothesis on the solution, not derived. ELV1 A2's null result says only that a C^2
  stationary field has no null where rho > 0. It does not bound |grad u| from below, so it cannot discharge R3-H.
Word: **R3 PROVED (PARTIAL: R3-H)** if T1-T2 close.

## R4. Toward the strong form

- R4-T1 `strong_EL_ae`: under R2's hypotheses on W, every component of the flux A(Grad a) has weak derivatives in
  L^2(W') for each open W' whose closure is compact in W, and its weak divergence equals rho a.e. on W'. For form B
  off nulls (R3): div(mu(|grad u|/a0) grad u) = 4 pi G rho a.e., which is the strong field equation the scorecard's
  lattice approximates.
- Named residual R4-H: C^{1,alpha} / C^2 (De Giorgi-Nash-Moser for the differentiated equation; Uhlenbeck /
  DiBenedetto / Lieberman for the degenerate p-type flux). Attempted only if R1-R3 land fast. Otherwise named, not
  claimed.
Word: **R4 PROVED (a.e. strong form; PARTIAL: R4-H)** if T1 closes.

## MUTATE (predictions fixed now)

- M-lam: `nirenberg_bound` with the hypothesis 0 < lambda weakened to 0 <= lambda. The twin's proof fails (exit != 0).
  Library witness: for A = 0, (Mon_S) holds with lambda = 0, and every a in V is a weak solution with rho = 0, so the
  weak equation then constrains nothing.
- M-T: `poisson_H2` with the H^2 identity's weight lambda_k^2 replaced by lambda_k (sum lambda_k c_k(u)^2 in place of
  ||f||^2). The twin's proof fails (exit != 0).
- Controls: unmutated twins exit 0.

## Hygiene

`lake build SOB1` (LEAN_NUM_THREADS=2; lake 4.34 has no -j), peak RSS under 6 GB; zero sorry; `#print axioms` =
[propext, Classical.choice, Quot.sound] for every target; never ChainCert; explicit-path commits; push by replay
limited to SOB1 paths. `SOB1_SPINE_PATCH.md` is updated per stage, and the verdict is given first.
