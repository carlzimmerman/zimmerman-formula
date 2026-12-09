# MSB1 frozen criteria: is the filtered phantom's boost kept for moving wide binaries and galaxies?

Written 2026-12-08, before any MSB1 script or number. Committed alone. Opened on Carl's words "Yes, freeze it", in reply
to MSP1's closing offer.

Information only: adopts nothing and changes no gate word. G2, G8 and every G row stay as recorded. kappa = 1/2, 5.41
and ell FITTED. Footings never pooled. No particle is used. No fetch.

**Not blind.** Read before writing:
- **MSP1's RESULT** (origin 60b3d8aaf3). With the Sun at 370 km/s on SEF2's 660 window cells, the phantom's tidal
  multiplier M at the Sun depends on lambda_s alone:
  - M < 1 in 331 cells and M < 0.1 in 192 (supersonic cells, lambda_s ≲ 5e-8);
  - resonance near c_chi_band ≈ v (lambda_s ~ 3e-7, M up to 1.63);
  - M - 1 <= 0.12 / 0.15 for lambda_s >= 1e-6.
- **MSP1's pointer.** The phantom's monopole, the boost itself, was not computed; it has a different k weight.

## 1. Question

In SEF2's member (q = 2u A . D chi) on its window, does a system moving through the khronon frame keep the filtered
phantom's boost? Two cases:
- local wide binaries at the Sun's 370 km/s, separations 5 to 30 kAU;
- galaxies at 600 km/s, radii 1 to 30 kpc.

## 2. The quantity (frozen)

Same frozen-Fourier system as MSP1. Per mode Phi(k, omega) = Phi(k, 0)(1 + R), with:
- R = kappa_F omega^2 / (omega_chi^2 - omega^2) and omega = k v mu;
- kappa_F = (c F^2 + kappa)/(1 + c F^2) and F^2 = exp(-(k ell)^2);
- omega_chi^2 = V/K, V = rho~ + lambda_s c^2 k^2 (rho~ the band's rho~_min), K = kappa_F/(1 - kappa_F).

The filtered phantom spectrum, with its F = 0 khronometric part subtracted as in MSP1, is:

    S_0 = 1/(1 - kappa_F) - 1/(1 - kappa)
    S_v = (1 + R_F)/(1 - kappa_F) - (1 + R_inf)/(1 - kappa)

**Orientation-averaged boost (graded).** Average over the direction of the separation (binaries' orientations are
random; a disc's azimuth averages the rest). The phantom's radial acceleration at separation r from a point mass is
proportional to

    g(r) ∝ ∫_0^inf dk k j1(k r) Sbar(k),   Sbar = (1/2) ∫_{-1}^{1} S dmu

using phi_N ∝ 1/k^2 and d/dr j0(kr) = -k j1(kr). The mu average is closed form in MSP1's PV moments:

    (1/2) ∫ (1 + R) dmu = 1 + kappa_F I2(s) / 2,   s = omega_chi^2 / (k^2 v^2)

I2 is MSP1's PV ∫ mu^2/(s - mu^2) dmu, computed in t = 1/s as in MSP1 (D4 there).

**The ratio:** B(r) = g_v(r) / g_0(r), moving over static.

**k grid.** kl runs from 1e-9 to 8 (F^2 < 1.7e-28 beyond). It is a log grid, joined to a uniform grid with at least
40 points per period 2 pi / r wherever k r > 1. Simpson rule on each piece.

**Along and across v (information).** The l = 2 term adds -5 j2(kr) Sbar_2 for x parallel to v and +5/2 j2(kr) Sbar_2
across it, with Sbar_2 = (1/2) ∫ P2(mu) S dmu. This is closed form in I2 and I4. B_par and B_perp are printed.

## 3. Readings, per footing

- **Cells:** SEF2's 660 window cells, regenerated with SEF2's code as in MSP1. ell = 6.978 kAU; c = w, the band
  tangent (0.3084 / 0.3588). This is the graded reading.
- **Binaries:** v = 370 km/s at r = 5, 10, 20 and 30 kAU.
- **Galaxies:** v = 600 km/s at r = 1, 3, 10 and 30 kpc.
- **Information:**
  - c = 0.5 and 1;
  - binaries at 300 km/s;
  - galaxies at 300 and 1,000 km/s;
  - B_par and B_perp;
  - the joint count with MSP1's planet rows, the cells passing MSP1 and both MSB1 rows.

## 4. Rows per cell

- **BB, binaries:** |B(r) - 1| <= 0.10 at all four binary radii.

  Why 0.10: a 10 % change of the boost moves an excess gamma - 1 ≈ 0.1 to 0.2 by 0.01 to 0.02. That is below DR4's
  ±0.03 statistical error on gamma.
- **BG, galaxies:** |B(r) - 1| <= 0.10 at all four galaxy radii.

  Why 0.10: in the outer disc (nu ≈ 2 to 5), a 10 % change of the boost is 5 to 8 % of g, about 0.03 dex. That is
  below the RAR's scatter.
- **A cell passes** if BB and BG pass.

## 5. Words, per footing

| word | condition |
|---|---|
| **BOOST KEPT FOR MOVING SYSTEMS** | all 660 window cells pass |
| **BOOST KEPT IN PART** | some cells pass; the surviving lambda_s and kappa ranges, the count, and the BB-only and BG-only counts are printed |
| **BOOST LOST FOR MOVING SYSTEMS** | no window cell passes |
| **NOT EVALUABLE** | a control fails |

## 6. Controls (a failed control makes the word NOT EVALUABLE)

- **KB1:** v = 0 gives B = 1 exactly in every window cell, at every radius.
- **KB2:** the j1 quadrature on S = exp(-(k ell)^2) matches the analytic
  -d/dr[(pi/(2r)) erf(r/(2 ell))] to 1e-6 relative, at r = 0.5, 5, 30 kAU and 1, 30 kpc.
- **KB3:** the mu-averaged moment 1 + kappa_F I2/2 matches a numeric symmetric-excision PV of (1/2)∫(1 + R) dmu to
  1e-6 at 20 random s, both signs.
- **KB4:** lambda_s = 1e3 gives |B - 1| <= 1e-6 at every radius and both speeds.
- **KB5:** the tidal multiplier M_zz from this script's machinery (k^2 weight) reproduces MSP1's msp1.json on its first,
  middle and last window cells per footing, to 1e-4.

## 7. MUTATE and Lean

- **MUTATE:** S_v is multiplied by 10, so B becomes 10 B. Every footing must read BOOST LOST FOR MOVING SYSTEMS. A cell
  could pass only if every one of its eight B values sat in [0.09, 0.11]. If the mutant does not read LOST, that is
  stated, not repaired. Own output files.
- **Lean:** `MSB1.lean` re-derives each footing's word from (cells passing, 660). It must exit 0. `MSB1_MUTATE.lean`
  claims another word and must exit 1.

## 8. By hand, before any number

- **Binaries.** At r of 5 to 30 kAU the relevant k (about 1/r to 1/ell) has k^2 v^2 K ≫ |rho~|. So s ≈ lambda_s c^2 /
  (K v^2), the same ratio that set MSP1's M. B should track M in shape, with the monopole weight in place of k^2:
  - suppressed (B ≪ 1) for lambda_s ≲ 5e-8;
  - resonant (B > 1.1) near 1e-7 to 1e-6;
  - |B - 1| <= 0.1 needs about lambda_s ≳ 2e-6.

  Expected BB pass: about 1/3 of the window by count.
- **Galaxies.** At r ≳ 1 kpc, k ≲ 3e-20 m^-1, and k^2 v^2 K ≈ 1e-28 is comparable to |rho~| ≈ 2.6e-28 s^-2.
  - The tachyonic rho~ makes |s| large at the smallest k, which protects B.
  - V crosses zero at k_c = sqrt(|rho~| / (lambda_s c^2)), which is 1/k_c ≈ 0.6 kpc at lambda_s = 1e-6 and larger at
    smaller lambda_s. There every v outruns the khronon, and Sbar dips to about S - kappa_F.

  So galaxies at 1 to 30 kpc lose part of the boost where 1/k_c falls in that range, lambda_s ≲ 1e-6. Expected BG:
  pass for large lambda_s, partial fails below.
- **Guess:** BOOST KEPT IN PART on both footings, with surviving cells at lambda_s ≳ 2e-6, about 1/3 of the window.
  The binaries set the cut.
- **What the guess would mean.** The window's low-lambda_s half, which MSP1 found safe for the planets, would be the
  half where moving systems lose the boost. The member's viable window would narrow to the stiff-clock end.

## 9. What MSB1 does not do

- **No nonlinear solve.** The boost is the linear frozen-Fourier phantom (response c constant over the band), not the
  law's nu at each radius. B is a ratio of linear phantoms.
- **No EFE geometry beyond the l = 2 information.**
- **No velocity distribution.** Single speeds only.
- **No time dependence beyond uniform motion.**
- **It changes no G row.** A BB or BG failure is a pointer for G2 and the galaxy rows, not a grade.
