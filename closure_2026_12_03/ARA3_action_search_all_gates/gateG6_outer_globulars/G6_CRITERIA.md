# ARA3 gate G6 (outer globular clusters) for Arm A's kernel: rule written before any Arm A number

Written 2026-12-02, before any Arm A dispersion or chi2 was computed. Parent rule: ARA3 `FROZEN_CRITERIA.md` row G6
("the record's row recomputed for the family's law, with the record's EFE treatment; the literature status is quoted
beside"). The wide-binary fit carried no registered label when this was written. kappa = 1/2 FITTED. Footings never
pooled. Rule 6 stays ADOPTED. Adopts nothing.

## The record's row (what is recomputed)

`doors_push_2026_10_22/D10_native_Lstar/` (frozen e3333cb274, amendment A1 ecec1ce9e7, result 3ac0573063). Data,
clusters, Plummer mass model, MW field, Upsilon_V priors P1-P3, binary-aware likelihood (CFG334 generator, per-cluster
e_c), estimator E-P, f_b = 0.3 and the 18 cells (2 footings x P1-P3 x E_lo/E_mid/E_hi) are taken unchanged. Only the
law changes: one-field AQUAL div[mu(|grad Phi|/a0) grad Phi] = 4 pi G rho with x mu(x) = y, mu = 1 - exp(-sqrt y)
(nu_RAR = 1/(1 - exp(-sqrt y))), a0 = 9.3603e-11 (canonical) / 1.1312e-10 m/s^2 (alt), no screening length.

EFE treatment (the record's): the cluster sits in the uniform total Galactic field g_e at its R_GC, solved nonlinearly
in 2D (D10's axisymmetric finite-volume grid, Newton with the exact Jacobian), isotropic Jeans on the monopole.
Primary: g_e from Arm A's own law applied to D10's Hernquist baryons (M_b 4e10 / 6e10 / E_hi, a_H = 3 kpc). Variant
(reported): g_e from D10's simple-law field, as in D10.

## Validation first (must pass before any Arm A number is read)

- V-a: the generalized solver with D10's kernel mu = x/(1+x) reproduces D10's stored sigma tables at L* = 0 and at
  Newton for all 24 footing x bracket x cluster tables and 15 Upsilon values (E-P, E-V, E-W) to < 1e-6 relative.
- V-b: the binary likelihood tables recomputed with D10's seeds equal D10's stored tables (max |d ln L| < 1e-9) and
  e_c equal to 1e-9.
- V-c: from D10's stored sigma tables and the recomputed likelihood, D10's 18-cell table is reproduced: L*_95,
  dchi2_AQUAL, dchi2_Newton, chi2_min to < 1e-6.
- Arm A kernel checks: the inversion x mu(x) = y to 1e-12; dq/dx against a finite difference to 1e-6; the isolated
  2D solve against the algebraic nu_RAR law (exact for spherical AQUAL) to < 2e-3 in sigma_p; the linear EFE solve
  against a Fourier route with Arm A's background derivatives to < 2e-2; grid doubling and r_out x 10 change
  sigma_p by < 5e-3.
- A planted twin (inside the solver only, the kernel is evaluated at the wrong argument: mu(x) = 1 - exp(-sqrt x),
  i.e. nu_RAR's y replaced by x, the AQUAL/QUMOND argument slip) must fail at least one of these checks; the twin
  run exits non-zero. (Edited before any number: the first wording, "loses the square root", has no positive
  solution of x mu(x) = y for x < 1 and would crash rather than mislead.)

## The statistic and the word (per footing)

- chi2_ArmA(cell) = -2 sum over the primary set (NGC 2419, Pal 4, Pal 14) of ln of the Upsilon-marginalised,
  binary-aware likelihood, exactly D10's function.
- The record's row: dchi2_rec = chi2_ArmA - chi2_min, with chi2_min the minimum over D10's grid (AQUAL simple,
  24 L* values, Newton) and Arm A itself, per cell. Excluded in a cell iff dchi2_rec > 3.84 (D10's threshold).
- Printed beside: dchi2_Newton = chi2_ArmA - chi2_Newton per cell.
- **FAILS** on a footing iff Arm A is excluded in all 9 cells of that footing (the record's wording for the
  unscreened law: "excluded in all 18 cells"). **PASSES** iff dchi2_rec <= 3.84 in all 9 cells. Otherwise
  **NOT DECIDED (Upsilon-prior-limited)**, with the count of excluded cells.
- Robustness label (does not change the word, is written beside it): at the least-excluded cell of each footing,
  the variants f_b = 0 (most favourable to a boost), E-V, MW field from the simple law, and a mass-segregated tracer
  (tracer Plummer scale 0.8 a) are printed. If any of them brings dchi2_rec <= 3.84 there, the word carries
  "(not robust to <variant> in the <cell> cell)".
- Reported only: all four clusters, f_b 0 / 0.1 / 0.5, E-V and E-W, per-cluster dchi2, the Upsilon_V each cluster
  needs under Arm A at its observed sigma (profile likelihood, 1 and 2 sigma ranges), Pal 14 with the original
  published dispersion if the literature read confirms it, and the same row for two other one-field kernels
  (standard mu_2 and sharp mu_10) to show whether the result depends on kernel softness.

Words: PASSES / FAILS / NOT EVALUATED / NOT DECIDED (with its label). Never "confirmed".
