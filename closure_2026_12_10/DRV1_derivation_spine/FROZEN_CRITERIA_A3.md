# DRV1 addendum A3 — S10c-disc 3-D existence via the Newtonian potential (frozen criteria, 2026-12-10)

Committed ALONE, before any A3 Lean module, script or number. Base: `FROZEN_CRITERIA_A2.md` (fedeb9a3b6) section 3
item (ii), whose route A3 follows; the spine as of origin d2fc0220ee (A2 RESULT; ELV1 patch 3 already applied there).
A3's departures go in `DEPARTURES.md` under "A3". Carl's decision (2026-12-10). Information only; adopts nothing;
changes no gate word. kappa = 1/2 and 5.41 FITTED.

## 1. Read before freezing (not blind)

Mathlib (pinned): `HasCompactSupport.contDiff_convolution_right` / `hasFDerivAt_convolution_right` (smoothness of
f * g for g C^n with compact support, f locally integrable); `locallyIntegrable_of_norm_le_rpow` (|x|^-alpha,
alpha < dim); `integral_fun_norm_addHaar` (radial integrals); `volume_ball_fin_three`; `integral_comp_smul`;
`integral_mul_fderiv_eq_neg_fderiv_mul_of_integrable` (integration by parts on R^n); `integrable_rpow_neg_one_add_norm_sq`.
Mathlib has no Newtonian potential, no Green's identities, no mean-value property or Liouville theorem on R^n.

## 2. Targets (E = EuclideanSpace R (Fin 3), Lebesgue volume; Lap = sum of second derivatives along the 3 axes)

- N1 the kernel: 1/|x| is locally integrable on R^3.
- N2 regularity: for rho C^2 with compact support, u = -G (1/|.|) * rho is C^2.
- N3 derivative under the integral: Lap u(x) = -G integral (1/|t|) (Lap rho)(x - t) dt.
- N4 the regularized kernel: for k_eps(t) = (|t|^2 + eps^2)^(-1/2), Lap k_eps = -3 eps^2 (|t|^2 + eps^2)^(-5/2)
  (pointwise, eps > 0).
- N5 its mass: integral of 3 (1 + |s|^2)^(-5/2) over R^3 is 4 pi.
- N6 approximate identity: integral 3 eps^2 (|t|^2 + eps^2)^(-5/2) psi(t) dt -> 4 pi psi(0) as eps -> 0 for psi
  continuous with compact support.
- N7 integration by parts: integral k_eps Lap psi = integral (Lap k_eps) psi for psi C^2 with compact support.
- N8 removing the regularization: integral k_eps Lap psi -> integral (1/|t|) Lap psi.
- N9 Poisson: Lap u = 4 pi G rho at every point (from N3, N6-N8).
- N10 uniqueness: a C^2 function on R^3 with Lap h = 0 that tends to 0 at infinity is 0 (weak maximum principle with
  h + delta |x|^2 and the one-variable second-derivative test); hence the decaying solution of N9 is unique.
- N11 QUMOND's second step, stated: the phantom source field V = nu(|g_N|/a0) g_N (V = 0 at g_N = 0) is continuous
  on R^3 and |V| <= |g_N| + sqrt(a0 |g_N|); with |g_N| <= C/r^2 at large r, |V| = O(1/r). What existence of the
  second solve needs is stated exactly (V not compactly supported, decaying only like 1/r; not C^1 at field nulls).

Each target ends PROVED or as a precisely named residual. N11's analytic step (Helmholtz projection / Riesz
transforms on L^p, p > 3) is expected to stay a residual.

## 3. Words

S10c-disc moves to PROVED only if N1-N11 all close; otherwise it stays PROVED (PARTIAL) with the residual narrowed
to the exact targets left open.

## 4. MUTATE and hygiene

MUTATE: N4's coefficient 3 eps^2 -> 2 eps^2 (and any second twin added is predicted in the script before its run).
Predicted sets are written in the script before the first run. As A1/A2: LEAN_NUM_THREADS=2, peak RSS under 6 GB,
`#print axioms` only Lean's three, no `sorry`; error or sorryAx dependence counts as fail.
