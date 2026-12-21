CERTIFIED for beta + lambda ≠ 0: the step from the action to the stability formula, and the health of the adopted law, are proved in Lean. SHO9's separate case beta + lambda = 0 is not certified.

# SHO18: Lean certificate of the stability formula

Information only. Adopts nothing, moves no gate word. kappa = 1/2 is FITTED. No value of kappa was computed, so no trial is
added to the count. Lean certifies that conclusions follow from premises, not the premises.

## The chain

Density: N sqrt(h) [(1-beta) K_ij K^ij - (1+lambda) K^2 + R3 - 2 J(Y)], Y = a_i a^i, a_i = d_i ln N, with lapse exp(Phi), space
metric exp(-2 Psi) delta_ij and a shift S_i. Notation: x = g/a0, p = x(1 - mu), C = cos^2(theta),
s = 2 + beta + 3 lambda, Z = 2(1-beta) s/(beta+lambda), G = 2(2-A)/A.

| step | status | theorems |
|---|---|---|
| 1. Christoffel symbols, Ricci scalar and K_ij computed from the metric; the density is a divergence plus first-derivative terms. Exact, no expansion | certified | `Chr_closed`, `curvature`, `curvature_term`, `density_from_metric` |
| 2. The divergence drops out for localised changes | certified | `divergence_drops` |
| 3. Weak static fields: density / eps^2 -> 2 (grad psi)^2 - 4 grad phi . grad psi - 2 J | certified, point by point, a0 scaled with the field | `static_weak_field` |
| 4. Static action -> div[(1+J') grad phi] = 4 pi G rho, general phi in three dimensions, both directions of the implication | certified, first variation is an actual derivative | `var_phi`, `var_psi`, `static_law` |
| 5. Second variation of -2J on a background is A(theta), any inner product space | certified | `radial_second`, `hessian_is_Aang` |
| 6. Plane wave put into the metric; second derivative in its amplitude | certified, no premise needed | `red_wave_jet`, `wave_second_order` |
| 7. Phase average, short waves: the background survives only inside A(theta) | certified | `avg_quad`, `D2_limit`, `shortwave_limit` |
| 8. Shift and lapse removed; Z z'' = -G k^2 z | certified, by squares and by the Euler-Lagrange equations | `complete_squares`, `mode_equation` |
| 9. Bounded for all initial data exactly when G/Z > 0; growing solution exp(k sqrt(-G/Z) t) otherwise | certified | `bounded_iff`, `growing_mode`, `all_bounded` |
| 10. p > 0 and p' < 0: growth at any rate in some direction, either sign of Z | certified | `falling_pull_unstable` |
| 11. Adopted law: 0 < A < 2 everywhere, all waves bounded | certified | `adopted_A_range`, `adopted_healthy`, `adopted_from_action` |
| 12. A twice differentiable law whose pull tends to zero, and the usual galaxy kernel, are unstable somewhere | certified | `ending_law_from_action`, `kernel_from_action` |

The task allowed the second-order expansion to be a named premise. It turned out to be provable, so it is not a premise.

## Top theorem: `action_to_stability`

Premises, all visible in the statement:
1. J has a continuous slope J1 at every argument and a second derivative at the background value; a0 > 0.
2. beta + lambda ≠ 0 and Z ≠ 0.
3. An open bounded region U with continuous matter density; both potentials equal phi0 (twice continuously differentiable), the
   flux J1 grad phi0 is continuously differentiable, and the static action is stationary.
4. A point where grad phi0 ≠ 0, with phi0 = 0 there (choice of units).
5. `ShortWaveLagrangian`: `Lag n` is the limit k -> infinity of the phase-averaged second-order density over k^2, with velocities
   of order k and shift of order 1/k. `shortwave_premise_holds` shows that an explicit Lagrangian meets it.
6. In the meaning of the words: a short wave obeys the Euler-Lagrange equations of `Lag`.

Conclusions:
- div[mu(|grad phi0|/a0) grad phi0] = 4 pi G rho in U, with mu = 1 + J'.
- If p > 0 and p' < 0 at the point: for every R there is a direction in which waves of every wavenumber k grow faster than
  exp(R k t).
- If Z > 0, 0 < mu < 1 and 0 < p' < 1: every wave in every direction stays bounded.

`uniform_background` shows that a background of every field strength exists.

## Main theorems

| name | plain meaning | premises beyond the definitions |
|---|---|---|
| `hiv_inverse`, `sqrt_det` | the inverse metric and volume factor used are the right ones | none |
| `curvature` | R3 = exp(2 Psi)(4 lap Psi - 2 (grad Psi)^2) | Psi twice continuously differentiable |
| `density_from_metric` | density = divergence + `red` | Phi, Psi smooth enough, Psi differentiable in time |
| `static_law` | stationary in both potentials iff lap psi = lap phi and div[(1+J') grad phi] = 4 pi G rho | region open and bounded, continuous rho, J' continuous, flux C^1 |
| `Jad_hasDeriv`, `adopted_static_law` | the adopted J gives mu = x/(1+x) | grad phi ≠ 0 in the region |
| `hessian_is_Aang` | second derivative of -2J(\|a + t u\|^2) is 2 A(theta) \|u\|^2 | a ≠ 0, mu differentiable there |
| `wave_second_order` | second derivative in the amplitude, from the metric | background at rest, equal potentials |
| `shortwave_limit` | averaged and divided by k^2, it tends to `Lsw` | as above, J twice differentiable at the background |
| `Adir_is_Aang` | the A(theta) of the wave belongs to the pull of the static law | nonzero background field |
| `mode_equation` | full system iff f = 2z/A, b = s z'/((beta+lambda) k^2), Z z'' = -G k^2 z | beta+lambda, A, k ≠ 0 |
| `marginal_no_wave` | where A = 0 the lapse equation forces z = 0 at this order | k ≠ 0 |
| `bounded_iff` | every initial data set has a bounded solution iff G/Z > 0 | k ≠ 0 |
| `falling_pull_unstable` | p > 0, p' < 0: growth faster than R k for any R | beta+lambda, Z ≠ 0 |
| `falling_slope_unstable_pos` | with Z > 0, p' < 0 alone is enough | beta+lambda ≠ 0 |
| `negative_pull_exception` | with Z < 0, p < 0 and p' < 0 no wave grows | see "One precision" |
| `adopted_healthy`, `adopted_from_action` | the adopted law: every wave bounded | beta < 1, s/(beta+lambda) > 0 |
| `falls_somewhere`, `ending_pull_falls` | a positive pull that comes down falls while still positive | differentiable pull |
| `muKer_is_kernel`, `kernel_falls` | the kernel 1/(1 - exp(-sqrt y)): pull positive and falling at some x between x(2) = 4.63 and x(4) = 16.3 | none |
| `wave_chain`, `action_to_stability` | the chain | listed above |

## One precision, and no error found

- "p' < 0 at a point gives a growing wave for either sign of Z" needs p > 0 when Z < 0. If p < 0 and p' < 0 with Z < 0, then
  A < 0 at every angle and no wave grows (`negative_pull_exception`); such a theory has a wave of negative kinetic energy instead.
  SHO9's section 3 and its Lean file state p > 0. Its closing sentence ("p' >= 0 as necessary") leaves this out; its no-ghost
  condition Z > 0 covers the gap.
- Every formula of SHO9 (sections 1 and 2, beta + lambda ≠ 0) and SHO2 (A2: stiffness 2 d/dx[x(1-mu)] along and 2(1-mu) across,
  kinetic term 2(3 lambda - 1)/(lambda - 1) in its own notation, range 0 < a < 2) agrees with what is proved here.
- In this limit the vacuum constant of J and the leftover background terms are smaller than the kept terms by 1/k^2 after the
  phase average (`D2_limit`).

## Still not certified

1. That a wave on the true, slowly varying background follows the limit equations for the time it needs to grow. The proof takes the
   density at one point and lets k grow. Growth inside a finite shell is numerical in SHO9.
2. The case beta + lambda = 0 (omega^2 = 4 pi G rho_ph (2-A)/A), where the next order decides.
3. A sharp end. The theorems need J twice differentiable. A pull that jumps to zero is outside them: they say nothing at the jump.
4. Vector and tensor disturbances, and that they do not mix with the scalar one. Only scalar waves in the given metric form are put
   in. That this form is general for scalar waves (choice of coordinates) is not proved.
5. Disturbances of the matter. The background matter enters the static law only.
6. The static action's expansion is point by point; passing the limit through the integral is not proved.
7. Growth rates in years, added operators, coupling to matter and the published comparison stay as in SHO9. Healthy here means no
   growing short wave at linear order.

## What the certified chain covered already

DRV1 (Field) and ELV1 derive form B's one-potential static law from its static action; FPC1 forces mu from the cap principle; SRA1
reduces action (A), the form with the independent field P, to the static case. None treats the J(Y) clock action's extrinsic
curvature or waves on an accelerated background. ELV1's calculus of variations (`ELV1.Domain3`) is imported here.

## Files

- `SHO18.lean`, `compile.txt`: exit 0, 103 theorems, each on propext, Classical.choice, Quot.sound only. No sorry, native_decide or axiom.
- `SHO18_MUTATE.lean`, `compile_MUTATE.txt`: exit 1. 43 altered statements stand next to their originals; all 43 fail, no original does.
- `sho18.py`, `sho18.out`: 24 checks pass (3 of them rejected mutations), exit 0. The wave check rebuilds the density from the metric
  on a background that is not uniform.
