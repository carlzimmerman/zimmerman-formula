# TKS1 Lean result

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

**Word: THETA KEY EQUATIONS PROVED.** L1 to L5 build on the standard axioms (propext, Classical.choice, Quot.sound);
0 sorryAx (28 declarations, 28 axiom lines); 0 errors or warnings in the build log; all four twins fail as planted.

File `TKS1.lean`, namespace `TKS1`, imports `DJN1_A1` (and three named Mathlib modules for exp, sin/cos, sqrt).
The Lagrangian `Lq K m W` is DJN1_A1's `Lm` with `m (Q .thxx)` in place of `m (Q .th)`; DJN1's jets, `pd`, `Fld`,
`SmF`, `S`, `N`, `Jf`, `vel` and the operators `ELrho`, `ELP`, `ELPhi`, `ELth` are reused unchanged, and DJN1_A1's
`cold_hasDerivAt` is reused for the cold term along the `thxx` slot.

## Declarations

Standing hypotheses: `hm : ∀ r, m r ≠ 0`, `hm1 : ∀ r, HasDerivAt m (m1 r) r`, `hW : ∀ p, HasDerivAt W (W1 p) p`;
fields `SmF f`. L2/L3 add `hmc : ContDiff ℝ ∞ m`, `hm1c : ContDiff ℝ ∞ m1`; L4 adds `hW1 : ∀ p, HasDerivAt W1 (W2 p) p`.
theta_xx of a field is written `dx (dx f.theta) t x`.

| declaration | statement | extra hypotheses |
|---|---|---|
| `Lq`, `dLq` | the Lagrangian with m(theta_xx), and its differential | |
| `Lq_const_eq` | at constant m, `Lq = Lm` (bridge to DJN1_A1) | |
| `hasDerivAt_Lq`, `pdq_eq` | slot partials of `Lq` = `dLq` in the unit direction | |
| `pdq_*` (11) | slot partials; `.th` gives 0, `.thxx` gives `P thx + K rho^2 m1(thxx)/(2 m(thxx)^2)`, others as DJN1_A1 | |
| `EL_rho_q` | EL_rho = -S - K rho / m(theta_xx) | |
| `EL_P_q` | EL_P = S_x - W'(P) | |
| `EL_Phi_q` | EL_Phi = Phi_xx/K - (rho_b + N) | |
| **L1** `lock_q` | EL_rho = 0 at the event: rho = -(m(theta_xx)/K) S | K ≠ 0 |
| `Sm_flux_u` | K rho^2 m1(theta_xx)/(2 m(theta_xx)^2) is a smooth field | hmc, hm1c |
| **L2** `EL_theta_q` | EL_theta = N_t + (N v)_x + d_x d_x [K rho^2 m1(theta_xx)/(2 m(theta_xx)^2)] (unlocked, for all smooth fields) | hmc, hm1c |
| **L2** `charge_flux_q` | N_t + (N v)_x = -d_x d_x [m1(theta_xx) S^2/(2K)] | K ≠ 0; EL_rho on shell for y near x at time t; EL_theta at the event |
| **L3** `static_needs_flat` | m1 0 * d_x d_x (S^2) = 0 at the event | K ≠ 0; open U ∋ (t,x) with theta_x = 0 and EL_rho on U; dt N = 0 and EL_theta at the event |
| **L4** `eom_q` | d_x(v_t + v v_x) = -K (rho_b + rho) + (W2(P) - K) P_x | K ≠ 0; EL_P near x at time t; EL_Phi at the event |
| **L5a** `layout_mode_grows` | g = sqrt(D(l2 k^2 - Nb)) > 0, and exp(g t), (g/D) exp(g t) solve th' = D n, n' = -(Nb - l2 k^2) th | D, Nb, l2 > 0; k^2 > Nb/l2 |
| **L5b** `layout_rate_unbounded` | ∀ M, ∃ k, M < sqrt(D(l2 k^2 - Nb)) | D, Nb, l2 > 0 |
| **L5c** `layout_stable_without_key` | cos(w t), -(w/D) sin(w t), w = sqrt(D Nb), solve th' = D n, n' = -(Nb - l2 k^2) th | D, Nb > 0; l2 = 0 |
| **L5d** `uniform_mode_bounded` | c = m0/(k^2+m0), w = sqrt(K c (l2 k^2 - Nb)): cos(w t), (w/(Kc)) sin(w t) solve th' = -K c n, n' = -(Nb - l2 k^2) th | K, m0, Nb, l2 > 0; k^2 > Nb/l2 |

## Departures

- L2 and L3 assume m and m1 are C^infinity (`ContDiff ℝ ∞`) in addition to `HasDerivAt m (m1 r) r`: the flux is
  differentiated twice in x. This is a smoothness hypothesis on the key, not a change to the claim.
- L2's EL_rho hypothesis is "near the event along x at the same time" (`∀ᶠ y in 𝓝 x`), which is what the second x
  derivative needs; L3's neighbourhood is an open set U in (t, x).
- L3 is stated with the factor 1/(2K) divided out (K ≠ 0), as the brief allows.
- L5(a) adds the conclusion g > 0; L5(c) keeps l2 as a variable with the hypothesis l2 = 0 so the system is literally
  the same as L5(a)'s. The hypothesis Nb > 0 is unused in L5(a), (b), (d) (kept as frozen).
- Nothing else; no statement weakened.

## Twins (`mutate/`, each imports TKS1 and fails on its planted claim)

| twin | planted claim | exit | first error |
|---|---|---|---|
| M1 | L2 with the flux dropped: N_t + (N v)_x = 0 | 1 | linarith failed (line 18) |
| M2 | L3 concluding d_x d_x (S^2) = 0 with no m1 0 | 1 | linarith failed (line 20) |
| M3 | ∃ M, ∀ k, sqrt(D(l2 k^2 - Nb)) ≤ M | 1 | linarith failed (line 15) |
| M4 | L5(a) for k^2 < Nb/l2 with the same exponential | 1 | linarith failed (line 19, the positivity step) |

## Build

From the repository root: `bash closure_2026_12_10/TKS1_theta_keyed_stiffness/build_tks1.sh <temp dir>`. It rebuilds
FPC1_A6, DJN1, DJN1_A1 and TKS1 from source into the temp dir (lean binary called directly,
`LEAN_PATH=<tmp>:$(lake env printenv LEAN_PATH)`, `LEAN_NUM_THREADS=2`, `-R <lane> -o <tmp>/TKS1.olean`), writes
`tks1_axioms.out` and `tks1_mutate.out`, and exits 0 only if TKS1 builds, the sorryAx count is 0 and all four twins
exit nonzero with no import or name problem. Final run: exit 0.

## Limits

- 1+1 weak field; the reduction of the Lagrangian from the covariant action is cited, not proved.
- The L5 mode systems are algebra about given linear systems; they are not derived here from the field equations
  (that reduction is the sympy check's job, N1).
- L3 is a pointwise necessary condition at one event of a held zone; it does not construct or exclude a static
  solution.
