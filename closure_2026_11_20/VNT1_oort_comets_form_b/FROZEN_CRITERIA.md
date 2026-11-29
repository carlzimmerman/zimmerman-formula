# VNT1 frozen criteria: the Oort-cloud / detached-disk test of Vokrouhlický, Nesvorný & Tremaine 2024, scored for form B

Written 2026-11-20 before any number of this lane is computed. Fixed by sha256 (in `FROZEN_CRITERIA.sha256`).
Scratch lane, untracked (commit freeze until Gaia DR4). Adopts nothing. kappa = 1/2 FITTED; not theory closed.
Footings 9.3603e-11 / 1.1312e-10 m/s^2, graded separately, never pooled.

## Question

VNT24 (ApJ 968, 47; arXiv:2403.09555) find that unscreened AQUAL MOND with the Galactic external field fails the
long-period-comet binding-energy distribution and overpopulates the detached disk (q > 38 AU), for every transition
function they ran; they state screened theories are not excluded. Form B's Solar-System row is carried from the
screened action (PD1; BCS1 row 2, "carried, not recomputed for form B"). Does form B's own screened field in the outer
Solar System (30 AU to 1e5 AU) sit far enough below the class VNT24 excludes that their test cannot bite it?

## Inputs (read only, quoted)

- Form B's field around the Sun (CQ2 sealed prediction, v3s REST reading, the worst case; v3s MOVE is Newton exactly):
  radial excess dg_r = F G M / L*^2 with F on CQ2's grid 0.9876 to 0.9997 (this lane uses F = 1, an upper bound);
  L* floor 21.682 pc canonical / 22.849 pc alt.
- Non-central (anisotropic) part: a_nc = Q2 r, with Q2 = C6's max Q2 at L* = 24 pc (1.86e-34 canonical / 1.58e-34 alt
  s^-2) scaled to the floor as (24 / L*)^3, exactly as CQ2 line 124 does.
- Reference class VNT24 excludes (the bare law, unscreened, with the external field): Q2_bare = the record's own
  unscreened values (C6 check C4, E0 to E3) 2.183e-26 to 4.066e-26 canonical; the alt footing uses the same range scaled
  by nothing (reference only). Non-central bare acceleration a_nc,bare(r) = min(Q2_bare,min r, a0). Radial bare excess
  = law(g_N) - g_N with g_N = G M_sun / r^2.

## Statistics (each footing separately, on r = 30, 50, 100, 250, 500, 1000, 2000, 5000, 1e4, 3e4, 1e5 AU)

- **S1 (primary, non-central ratio).** max over r of a_nc,B(r) / a_nc,bare(r), with Q2_bare at its minimum (2.183e-26),
  which makes S1 larger (conservative).
- **S2 (detached-disk lift, absolute upper bound).** For q = 35 AU and a = 250, 500, 1000, 2000 AU: the change in
  orbital angular momentum over 4.5 Gyr if the full non-central acceleration acted at aphelion (r_a = 2a - q) with no
  orbit averaging: dL/L = r_a a_nc,B(r_a) T / sqrt(2 G M q). Statistic = max over a.
- **S3 (comet binding energies).** Fractional change of the Sun's potential at r = 1e4, 3e4, 1e5 AU from the radial
  excess: dPhi/Phi = dg_r r / (G M / r) = (r / L*)^2 F. Statistic = max over r.

## Verdict rule (per footing)

- **PASS** (the VNT24 test cannot bite form B) iff S1 <= 1e-3 and S2 <= 1e-3 and S3 <= 1e-3.
- **FAIL** iff S1 >= 0.1 or S2 >= 0.1 or S3 >= 0.1 (form B within a factor 10 of the excluded class, or a 10 % effect).
- **NO VERDICT** otherwise.

## Checks (all must pass for the verdict to stand)

- **K1.** The lane's anisotropic part at 30 kAU, Q2_B r^3 / (G M), reproduces CQ2's `anisotropy_bound_30kAU`
  (1.7178e-07 canonical / 1.2468e-07 alt) to 1e-3 relative.
- **K2.** (30 kAU / L*)^2 reproduces CQ2's sealed gamma_r - 1 at 30 kAU (4.450e-05 / 4.013e-05) to within the F range
  (relative difference <= 0.0125).
- **K3.** r = 1e5 AU is below 0.05 L* on both footings (the screened, linear regime CQ2 and C6 solved).
- **K4.** a0 from kappa = 1/2, H0 = 67.4, Omega_Lambda = 0.6847 / 1 reproduces 9.3603e-11 / 1.1312e-10 to 1e-4.
- **MUTATE.** `--mutate` scores the bare law in form B's place (a_nc,B -> a_nc,bare, dg_r -> law excess); it must
  return FAIL on both footings, or the rule cannot bite.

## Scope (stated before the numbers)

Not an N-body re-run of VNT24 and not their statistic: an order-of-magnitude bound that says whether their test can
see form B. A PASS means "the test cannot bite"; it is survival, never evidence for the framework. The screening is
carried from v3s (CQ2, C6) and not re-derived here.
