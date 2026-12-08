# SFR1 addendum A4 frozen criteria: form B's row G4 (rho_tau = D.P + rho_d > 0) on a galaxy in an external field

2026-12-08. Committed alone, before any A4 script or number. Information only: no word of form B changes, no new
grade. kappa = 1/2, 5.41, L* and ell FITTED. Footings never pooled.

**Not blind.** The author has read H2N1's frozen criteria (rows G1-G5, backgrounds B1-B5, the DEGENERATE class at
q <= 0), H2N1's RESULT line on the G = 0 root, H2N3's REVIEW (L1-L5, S5), and the keys of `h2n1_backgrounds.json`:
- B5 qmin is about 5.4e-6 canonical and 4.0e-6 alt, i.e. > 0;
- B3noscreen min_rho is -0.85 / -0.63: the Galactic phantom at the Sun without L* is already negative on record;
- B3 with L* is > 0.

**A correction to A3, stated before any number.** A3 said a negative rho_tau in form B is unbounded because
c^2 ∝ rho_tau G. But where D.P < 0 we have q = Pi/b < 0, so Theta = f''(q) = 0 and G = 0. The root is then the
degenerate one (H2N1 RESULT): Omega^2 = rho_tau (k^2/q_H - K), with k^2/q_H between K M_T and K M_L. That is bounded
in k. A4 grades this, not A3's sentence.

## Method (lean: no new field solve)

H2N1's solver (LSB1) is spherical, so it cannot hold an external field. A4 therefore uses the **linear external-field
lobe of the law's charge with the exact dust**, as the coordinating session allowed:
- Pi(r, theta) = lambda(y_e) d_zz phi_N, outside the galaxy, at r_L = 2 r_e. Here r_e solves g_N nu(g_N/a0) = g_e.
  lambda = y nu'(y) of the law (QUMOND form). Form B is AQUAL-type; its linear lobe has the same angular sign pattern,
  equal up to an O(1) factor. This is stated and not computed.
- Pi_min = lambda GM / r_L^3 (equator). The negative region is |cos theta| < 1/sqrt(3) outside the galaxy:
  volume fraction 0.577 of each shell. Mass fraction = 0.577 x M_b(> r_L)/M_b.
- **Dust, exact normalisation.** rho_d = -mu_K^2 Xi / K. Rule 6 (form B as adopted): inside the third caustic R_3 the law
  holds unscaled and the cold component is absent, so rho_d = 0 there. H2N1's own G4 grading used rho_d = 0 too.
  R_3 = 99.5 kpc x (M_b / 6e10 Msun)^(1/3). The record gives the Milky Way's R_3; the scaling with mass is an
  assumption, stated.
  Outside R_3: rho_d at most 200 x the cosmic dust mean, 4 pi G x 5.41 Omega_b rho_crit (a bound, not a profile).
- **b** = 4 pi G rho_DE = 4 pi a0^2 / (kappa^2 c^2). q = Pi / b.
- **Galaxies:** Hernquist 1e11 Msun (a = 3 kpc) and dwarf 1e9 Msun (a = 1 kpc), point-mass field outside.
- **External fields:** g_e = 0.01, 0.1, 1 a0. Both footings.

**Growth law in the lobe.** Theta = 0 there, so (mu_K = 0) Omega^2 = rho_tau K (M - 1), with M in [M_T, M_L]:
- M_T = 1/(1 - |Y|), M_L = 1/(1 - |Y|)^2, with |Y| = 1 - mu(x_e), mu = x/(1 + x) (form B's AQUAL law). This
  identification of Y is an assumption, stated.
- Gamma_max = sqrt(|Pi| (M_L - 1)) in s^-1, bounded in k. P9: for k below about mu_K the root tends to -rho_tau K > 0,
  which is stabilising.
- e-folds: over the crossing r_L / v with v = 300 km/s; and over 10 Gyr for a galaxy at rest in the khronon frame.

## Words

- **G8 FLAG CLEARED**: rho_tau > 0 everywhere, every case.
- **G8 FLAG STANDS: NEGATIVE CHARGE, UNBOUNDED**: rho_tau < 0 somewhere, with a rate unbounded in k.
- **G8 FLAG STANDS, BOUNDED**: rho_tau < 0 somewhere, with a bounded rate. The e-folds are printed.
- **NOT EVALUABLE**: a control fails.

## Controls

- **KB5:** isolated (g_e = 0) uniform ball of 5e10 Msun, R = 3 kpc: the law's charge is >= 0 everywhere, the sign of
  H2N1's B5 qmin > 0 (read from `h2n1_backgrounds.json`).
- **KD (planted negative dust):** rho_d = -2 x max Pi inside R_3, isolated: rho_tau < 0 must be flagged.
- **MUTATE:** Theta forced to 1 in the lobe (raw form wrongly on). Then c^2 = rho_tau G K/(K + G mu^2) < 0, unbounded,
  and the word must change.
- **Lean:** `SFR1_A4.lean` (word logic on integer-scaled numbers) exits 0; the mutant exits 1.

## Expectation (by hand)

**G8 FLAG STANDS, BOUNDED.**
- The lobe is negative in every case. Its r_L lies inside R_3 for most cases, so rho_d = 0 and no dust offsets it;
  where r_L lies outside R_3, the dust bound is far below |Pi|.
- L* (about 24 pc) is far smaller than r_L, so it cannot remove the lobe. P9's mu_K only adds the stabilising Jeans side.
- The rate is bounded. For a 1e11 galaxy at 0.1 a0 the growth time is of order 0.1-1 Gyr, so the e-folds over the
  crossing are O(1) and over 10 Gyr are O(10-100).
