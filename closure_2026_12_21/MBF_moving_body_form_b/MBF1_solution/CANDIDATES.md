# MBF1 CANDIDATES (written before any script or computed number)

Lane MBF1, analytic part of MBF (`../FROZEN_CRITERIA.md`). Information only: no gate word moves, nothing is adopted.
kappa = 1/2, 5.41 and L* are FITTED. Footings (canonical a0 = 9.3603e-11, alt 1.1312e-10 m/s^2) are never pooled.
The clock's cold component is cold dark energy, not a particle. MBF2 is not read.

Disclosure: while reading the record I made order-of-magnitude estimates in my head (ratios of densities, no tables).
No script has run and no number below is a result.

## What I will compute, and with which formulas

### A. Equations (sympy, `mbf1_equations.py`)
- Weak-field system of V3_FULL_PICTURE lines 53-56 with v_tau = -grad sigma. Check that the dust's Euler equation
  D v_tau/Dt = -grad phi + grad Xi is identically the gradient of Xi = phi - sigma_t + |grad sigma|^2/2 (Bernoulli form).
- Check that the system is a dust with conserved density rho_tau (continuity, from the khronon equation at beta = 0), whose
  potential Xi solves the elliptic hold equation 4 pi G rho_tau = div[(1 - mu) grad Xi] - mu_K^2 Xi (+ stiffness, below),
  so that Xi is fixed by rho_tau alone and phi by rho_b + rho_tau.
- Where gamma_L and P enter: P is the hold flux, D.P = the charge; the stiffness adds -(gamma_L/2)(D.P)_+^2, which in the
  weak field replaces M by M + L*^2 k^2/2 in the hold susceptibility (H4's chi); switched off where D.P < 0.
- Static held reduction: Xi = phi + C gives line 47 and, spherical with mu_K = 0, law S.
- **C4 Galilean check**: x' = x - w t, sigma' = sigma + w.x - w^2 t/2. Expect Xi, rho_tau, phi and every equation to be
  invariant, so the static held solution boosted together with its whole clock is exact. Expected breakers of the physically
  relevant case (body moving relative to a clock at rest far away): (1) ambient charge at rest streaming through the halo,
  (2) the Bernoulli constant: a single-valued sigma forces Xi - phi inside a carried halo to sit w^2/2 below the ambient
  value, which the mu_K^2 Xi term turns into an extra uniform charge mu_K^2 w^2/(8 pi G), (3) acceleration by a held host
  (X-D5: the host's pull cancels on the charge), which is not constant-velocity motion. The stiffness is a function of
  D.P only and is expected not to break the invariance.

### B. Linear order (sympy)
Linearise continuity, Bernoulli, hold and Poisson around a uniform charge rho_bar at rest, with the stiffness and mu_K, and
a source moving at w (omega = k.w). Expected:
  G_eff/G = (1 - s)/(1 - s - q),  q = 4 pi G chi/k^2 = 1/(M + L*^2 k^2/2) + mu_K^2/k^2,  s = q omega^2/(4 pi G rho_bar),
with the pole at H4's dispersion omega^2 = rho_bar(k^2/chi - 4 pi G). Cases: (i) rho_bar -> 0: G_eff = G (X15, control C3);
(ii) cosmic rho_bar: a Mach threshold w_t(k) = omega_H4(k)/k; (iii) local WKB inside the held halo with rho_bar -> the
phantom density and M -> M_theta(x). Share of the extra pull f_lin = (1 - q)/(1 - q - s). Thresholds compared with
sqrt(2GM/r), (G M a0)^(1/4) and H5's r_cap = 2GM/V^2.

### C. C2, term by term
Reproduce SHO30 / HSX2's moving-source formula G_eff/G = (1 + W)/(1 - W r), r = (2 + 3 lambda) v^2/lambda, from their
two linear equations, and recover G_eff -> 0 as lambda -> 0. Then list each difference from form B's PN system: (a) the
nonlinear charge transport div(rho_tau v) with v = w carried (absent in any quadratic action about a clock at rest),
(b) the lambda K^2 kinetic term (absent in form B), (c) background charge rho_bar, (d) stiffness, (e) mu_K. Expect (a) to
carry the whole difference between "share 1" and "share 0"; (b) to turn X15's bare G into SHO30's 0.

### D. Non-linear steady structure (analytic estimates, `mbf1_estimates.py`)
- Boosted held start: exact by C4 when there is no ambient charge and mu_K = 0. With ambient charge rho_amb at rest:
  bound the loss by eps_stream = rho_amb/rho_ph(r), eps_sweep = pi G rho_amb w t r^2/(G M_ph(<r)) (all charge swept
  through the cross-section in t = 10 Gyr piled inside r), eps_Bern from mu_K^2 w^2/(8 pi G), and the steady
  potential-flow term (X15 S3's p = 2 branch) 2 (w/v_c)^2 (r/R_h)^2 where it exists. f >= 1 - sum.
- Single-stream fold: an ambient stream meeting the carried halo at w >> c_s should fold (X10, X14); estimate its time.
- Unheld start (body entering a clock at rest with only ambient charge): the charge is conserved and cannot be created,
  so f ~ (ambient + focused charge inside r)/M_ph(<r), expected << 1 at every w (and at w = 0 on short times: halo
  assembly, not motion).
- Static law of line 47 at mu_K = 1e9 per Mpc: check whether mu_K^2 psi dominates beyond ~1/mu_K (expected: yes, then
  NOT EVALUABLE there).
- Tables per mass, radius, speed, footing, mu_K; Sun with the stiffness (screened inside L*) and without (information).

### E, F
Rows table from the outcomes above; smallest action change (beta or lambda K^2) only if a loss is found.

## What each outcome would mean
- Exact boosted solution + small eps: the carried law survives constant-velocity motion; X15 / HSX2's G_eff -> 0 is a
  linear artefact (charge frozen in the clock frame at first order) and applies to the unheld start only.
- A fold of the ambient stream: the frozen word NO STEADY STATE may apply even with f ~ 1 inside; the lead decides.
- Large eps for hosts (satellites, cluster members): the law's survival depends on the ambient charge and the
  record's T3 (acceleration), not on constant-velocity motion as such.
- If the boosted solution is not exact (a term breaks C4), that term sets v_t.

## Controls
C1 (w = 0 gives line 47 / law S), C2, C3 (X15 linear and H5 r_cap), C4 as above. Every script has MUTATE=1 writing
`*_MUTATE.out` and exiting 1. Lean `MBF1.lean` (linear response identities and the threshold inequalities, Galilean
Bernoulli shift) with `MBF1_MUTATE.lean` whose every altered statement fails.
