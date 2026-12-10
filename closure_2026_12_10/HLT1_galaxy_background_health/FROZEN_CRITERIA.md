# HLT1 FROZEN CRITERIA: health of form B's clock + law sector on a galaxy background (P0 != 0)

Lane HLT1, 2026-12-10, from Carl's decision of 2026-12-10 to keep pushing on the honest gaps. Committed alone, before
any HLT1 number is computed. Information only: adopts nothing, changes no gate word and no spine count. kappa = 1/2,
5.41 and L* stay POSTULATE-FITTED (MCM1 / LSM1 / BST1: independent inputs). Footings never pooled (every sign below is
scale-free in a0; numbers are given per footing where a0 enters). Cold dark energy is a gravitating field component.
DRV1's files are not edited; a row change for S14b, if any, goes to `HLT1_SPINE_PATCH.md` as a proposal.

## 0. The gap

- SKY1 (`closure_2026_12_10/SKY1_screen_from_the_action/RESULT.md`, M1 case ii; `sky1_derive.out` lines 18-20): a held
  clock in a uniform field, 1+1 D, metric fixed (N = exp(g x)), frozen coefficients, gives
  det M = -(1/K)[omega^2 (K^2 W2 mu_K^2 + K k^2 + f2 gamma_L k^2 mu_K^2) + 3 K P0 g k^2 (K^2 W2 + f2 gamma_L k^2)],
  so omega^2 < 0 for P0 g > 0: a conjugate pair, read alone a gradient instability.
- DOF1 (`closure_2026_12_05/DOF1_constraint_analysis_degrees_of_freedom/RESULT.md` section 4): "Not computed here: the
  spectrum about a background with P0 != 0".
- DRV1 row S14b: khronon / light-cone health PROVED (PARTIAL) on Minkowski / FRW only; residual "non-FRW backgrounds"
  (`closure_2026_12_10/DRV1_derivation_spine/SPINE.md` gap (vi)).

## 1. Record read before this file (cited, not re-run unless a control below says so)

- Action (A), ADM form U: DOF1 RESULT section 1 (the Lagrangian printed there, QX17's E1-E4 reproduced to <= 2.5e-51).
- PN Lagrangian of the clock + law + Newtonian metric: H4 A1 (`rebuild_2026_10_22/H4_v3_saddle_stability/README.md`),
  H2N1 `h2n1_symbol.py` (L = -|grad phi|^2/2K - rho_m phi + P.grad Xi - W - F(div P) + mu_K^2 Xi^2/2K,
  Xi = phi - sigma_t + |grad sigma|^2/2). Its quadratic action has khronon gradient energy rho_tau |grad dsigma|^2/2 with
  rho_tau = D.P - mu_K^2 Xi/K = D.P + rho_d (the khronon fluid's density: phantom plus cold component).
- The record's coupled dispersion (H4, H2N1 S2): Omega^2 = rho_tau (k^2/chi - K), chi = xi.(H + G xi xi^T)^-1.xi + mu_K^2/K,
  G = gamma_L F''(Pi). H2N1 graded it on spherical backgrounds only (B3-B5), with rho_tau > 0 there.
- H4 (v3, two-sided stiffness): where rho_tau < 0 (two-body saddles, external-field lobes) the pair is UV-unbounded
  (Gamma = L* k sqrt(2 pi G |rho_tau|)): ILL-POSED. X3 (switched stiffness, adopted in v3s) and H5: on the soft side
  (D.P < 0) the rate is bounded, 0.006-0.20 e-folds over the region's life, lobes N_path <= 0.048: BENIGN.
- Form B differs from v3s by P9 (mu_K > 0) and the Pi^6 blend (F'' = 0 at Pi <= 0, F'' > 0 at Pi > 0; H2N1 S4).

## 2. Backgrounds and regimes

- **B0 (SKY1's own case, test field).** 1+1 D, N = exp(g x), uniform P0 with K W'(K P0) = g (Pi0 = 0), held clock
  Q0 = 1/N; and B0' with P0(x) = P0 + s x (Pi0 != 0) as the control that the gradient coefficient tracks rho_tau.
  Reproduce SKY1's frozen Hessian symbol first (control K0), then compute the symbol of the linear Euler-Lagrange
  operator, which keeps the first-order background-gradient terms (c(x) chi_x chi_xx = -c'(x) chi_x^2/2 + total
  derivative) that a Hessian-at-a-point symbol drops. These terms are of the same order (g k^2) as SKY1's 3 P0 g k^2.
- **B1 (uniform host, gravity coupled).** PN Lagrangian above, 3+1 D, fields (dphi, dsigma, dP_1-3): the Newtonian metric
  perturbation is dynamical (Poisson = the Hamiltonian constraint at PN order), not frozen. H uniaxial with the record's
  M_T = K(1 + x0), M_L = K(1 + x0)^2. Regimes: deep x0 = 0.01, transition x0 = 1, Newtonian x0 = 10; screen on (G > 0,
  Pi > 0) / off (G = 0, Pi <= 0); mu_K = 0 and mu_K > 0 (P9); rho_tau > 0, = 0, < 0. Along and across the host field.
- **B2 (realistic radial / host fields).** (a) isolated spherical body under the law's static limit (AQUAL with
  mu(x) = x/(1+x)): sign of D.P at every r. (b) a body in a uniform host field (linear external-field response):
  D.P's angular pattern and size; where rho_tau < 0 can occur.
- Relativistic corrections beyond PN (shift, spatial curvature, tensor modes): DOF1 gives c_T = c and no propagating
  vector on Minkowski; on a weak static background they enter at relative order Phi/c^2 ~ 1e-6. Not computed; stated.

## 3. Definitions (frozen)

- **Ghost:** the kinetic coefficient of the khronon after the constraints (dphi, dP) are solved, chi(k), is <= 0 at
  some real k != 0 in a regime.
- **Gradient instability:** lim_{k -> inf} Omega^2 / k^2 < 0 (growth rate proportional to k, unbounded).
- **Bounded growth:** Omega^2 < 0 on a band of k with sup Gamma < infinity (no k-proportional rate). Reported with its
  rate; it is not a gradient instability.
- **Jeans branch:** Omega^2 < 0 only at k below the gravitational scale with rho_tau > 0 (gravitational collapse of a
  positive density). Physical, not a health failure; reported, not graded.
- **Relevant rate:** for any Omega^2 < 0 with rho_tau < 0, Gamma_max is compared with (i) the Hubble rate H0, (ii) the
  local dynamical rate sqrt(G rho_local), (iii) the residence time of a khronon element in the region (H5's t_res).
  RELEVANT if Gamma_max t_res > 1 for some region a gate or a galaxy sits in; the static worst case Gamma_max t_H is
  reported beside it as information.

## 4. Words (per regime; one lane word = the worst over gate regimes)

- **HEALTHY:** no ghost and no gradient instability in any gate regime. (Bounded growth, if any, is listed with its rate
  and relevance.)
- **HEALTHY WITH CUTOFF:** a gradient instability exists only at k above the effective theory's validity scale (stated).
- **UNSTABLE:** a gradient instability, or a ghost, or bounded growth judged RELEVANT, inside a regime where the law acts
  in galaxies. This is a gate-level problem: reported to Carl; this lane changes no word.
- **NOT EVALUABLE:** the coupled operator cannot be reduced in a regime, or the sign depends on an input the record does
  not fix.
- SKY1's pair gets its own word: **ARTEFACT** (vanishes once first-order background-gradient terms are kept),
  **CONFIRMED** (survives), or **CHANGED** (survives with a different coefficient).

## 5. Controls and MUTATE

- K0: SKY1's frozen symbol (3 P0 g k^2) reproduced from a re-typed copy of its Lagrangian.
- K1: Minkowski (g = 0, P0 = 0): omega = 0 double (DOF1, SKY1 case i).
- K2: B1's determinant at rho_tau, G, mu general equals the record's Omega^2 = rho_tau (k^2/chi - K) (H2N1 S2, H4).
- K3: H4's bounded rate sqrt(K |rho_tau| (M_theta - 1)) at G = 0, mu_K = 0.
- MUTATE (each must bite): (a) kinetic sign flipped (mu_K^2 -> -mu_K^2): a ghost appears; (b) Poisson dropped (dphi
  frozen): the -K rho_tau term disappears and the Jeans / anti-Jeans branch is lost; (c) two-sided stiffness on the soft
  side (G > 0 at Pi < 0): the bounded rate becomes k-proportional (H4's ILL-POSED).
- Lean (`fable_independent_2026/lean_2026/HLT1.lean`): sign / bound statements (gradient coefficient >= 0 for
  rho_tau >= 0; rho_tau < 0 forces the soft side when rho_d >= 0; soft-side rate bounded by K |rho_tau| (M - 1); kinetic
  coefficient > 0). 0 sorry, standard axioms; `HLT1_MUTATE.lean` with a flipped kinetic sign, a dropped constraint
  hypothesis and a two-sided stiffness must fail.

## 6. By-hand guess (written before computing)

- SKY1's pair: ARTEFACT. The Hessian-at-a-point symbol drops terms of the form c(x) chi_x chi_xx, which integrate by parts
  to -c'(x) chi_x^2/2, of the same order g P0 k^2 as the kept term. The full first-order coefficient should be the
  covariant rho_tau = D.P + rho_d, which is 0 at SKY1's point (Pi0 = 0, Q0 = 1): zero speed, as on Minkowski. B0'
  should give a coefficient equal to Pi0.
- B1: Omega^2 = rho_tau (k^2/chi - K); no ghost (chi > 0); c^2 = rho_tau G K/(K + G mu_K^2) >= 0 wherever rho_tau >= 0.
  Where rho_tau < 0, D.P < 0 is forced (rho_d >= 0), so the stiffness is off (G = 0) and the rate is bounded:
  Gamma_max^2 = K |rho_tau| x0 across, K |rho_tau| x0 (x0 + 2) along; at P9 the band starts at
  k ~ mu_K sqrt((1 + x0)/x0).
- B2: isolated spherical D.P > 0 everywhere; in a host field, lobes with D.P ~ -P2(cos theta)/r^3 across the field.
- Rates: below H0 in the external-field lobes, above it only in transient saddles (H4's LMC-MW row), which last ~0.04 Gyr.
- Lane word: HEALTHY (no ghost, no gradient instability in any gate regime), with bounded soft-side growth NOT RELEVANT;
  S14b's residual narrows from "non-FRW backgrounds" to "beyond PN order and nonlinear".
