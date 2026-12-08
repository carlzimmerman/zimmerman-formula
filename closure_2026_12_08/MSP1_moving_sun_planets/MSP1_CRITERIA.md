# MSP1 frozen criteria: the planets' lines for a moving Sun, with SEF2's cross-term floor

Written 2026-12-08, before any MSP1 script or number. Committed alone. Opened on Carl's words "Yes, freeze the moving-Sun
lane", in reply to SEF2's closing offer.

Information only: adopts nothing and changes no gate word (G8 stays as recorded; no G row changes). kappa = 1/2, 5.41
and ell FITTED. Footings never pooled. No particle is used. No fetch.

**Not blind.** Read before writing:
- SEF2's RESULT (origin 32a198d3c5). The member q = 2u A . D chi, with kappa = 2u - u^2, gives K = K0 + (1 + K0) w F^2.
  Its window is 660 cells per footing.
- FSY1's K1: SFA1 GA's static planet ratios at 6.978 kAU are:

  | footing | Earth | Mars | Saturn |
  |---|---|---|---|
  | canonical | 0.0570 | 0.5340 | 0.6811 |
  | alt | 0.0697 | 0.6521 | 0.8317 |

  The lines are Earth 8.6e-15, Mars 1.40e-15 and Saturn 6.9e-15 m/s^2.
- SFR1 A5: no khronon solution for a body moving relative to the cosmic frame is on record. Every static solution
  takes xi-dot = 0 for a body at rest in that frame.
- A by-hand derivation, done before this file. In SEF2's frozen-Fourier system with the member, a source moving at v
  makes every field depend on x - v t, so a = xi-dot = -i omega xi with omega = k . v. Eliminating chi gives
  -Phi^2 + kappa_F |Phi - a|^2 - V |xi|^2 + 2 rho Phi, with kappa_F = (c F^2 + kappa) / (1 + c F^2). Eliminating xi
  then gives

      Phi(k, omega) = Phi(k, 0) (1 + R),   R = kappa_F omega^2 / (omega_chi^2 - omega^2).

  Here omega_chi^2 = V / K, K = kappa_F / (1 - kappa_F), V = rho~ + lambda_s c^2 k^2, and c is the phantom's
  response coefficient.

## 1. Question

The Sun moves at v (370 km/s) relative to the khronon's cosmic frame. Does the member keep the planets under their
lines when that motion is included, on SEF2's window?

## 2. The quantity (frozen)

Frozen-Fourier estimate, not a field solve. The static anomaly at the planets is SFA1's filtered phantom. Its Fourier
spectrum is taken as

    S_0(k) = 1/(1 - kappa_F) - 1/(1 - kappa)   (proportional to c F^2 / (1 - kappa))

times phi_N(k), with c constant over the filter band. With the motion it becomes

    S_v(k, mu) = (1 + R_F) / (1 - kappa_F) - (1 + R_inf) / (1 - kappa)

The F = 0 part, R_inf, is subtracted because it is the khronometric (PPN) part that stage C graded through alpha_1
and alpha_2. Here mu = cos(angle between k and v).

The phantom's tidal tensor at the Sun is taken along v (zz) and transverse to it (perp):

    T_zz  ∝ ∫ dk k^2 F-weighted ∫ dmu mu^2 S,
    T_perp ∝ ∫ ... (1 - mu^2)/2 S

The multipliers are M_zz = T_zz(v) / T_zz(0) and M_perp likewise.

The mu integrals are principal values. The imaginary, wake part is odd in k . v and vanishes in the tensor at the Sun.
They are done in closed form, with s = omega_chi^2 / (k^2 v^2):
- PV ∫_{-1}^{1} dmu / (s - mu^2) = (1/sqrt s) ln|(sqrt s + 1)/(sqrt s - 1)| for s > 0, and
  -(2/sqrt|s|) arctan(1/sqrt|s|) for s < 0;
- the mu^2 and mu^4 moments follow algebraically.

The radial integral runs over k ell in [1e-3, 30] on a log grid.

**The moving planet ratio**, per planet, is the static ratio (FSY1 K1) times max(|M_zz|, |M_perp|). This bounds the
change over orientations.

## 3. Readings, per footing

- **c = w**, the band's tangent from `sfr1_a2.json` (0.3084 / 0.3588). This is the frozen reading.
- **c = m_e in {0.5, 1}**, information only: the secant at the external field, bracketed.
- **v = 370 km/s** is graded. v = 300 and 450 km/s are information.
- **Cells:** SEF2's 660 window cells (kappa, lambda_s), with rho~ the band's rho~_min and ell = 6.978 kAU.

## 4. Rows per cell

- **MP1, planets:** all three moving ratios <= 1.
- **MP2, quasi-static PPN:** the F = 0 khronon is not outrun, c_chi_inf = c sqrt(lambda_s / K0) >= v. Stage C's
  alpha_1 and alpha_2 are quasi-static results; a supersonic F = 0 khronon leaves them inapplicable, and the cell
  FAILS conservatively.
- **A cell passes** if MP1 and MP2 pass.

## 5. Words, per footing

| word | condition |
|---|---|
| **MOVING-SUN PLANET LINES MET** | all 660 window cells pass |
| **MOVING-SUN PLANET LINES MET IN PART** | some cells pass; the surviving kappa and lambda_s ranges and the count are printed |
| **MOVING-SUN PLANET LINES FAILED** | no window cell passes |
| **NOT EVALUABLE** | a control fails |

Information printed beside the word, not graded:
- the band khronon speed, c_chi_band = c sqrt(lambda_s (1 - kappa_F) / kappa_F) at F = 1;
- the share of window cells where v > c_chi_band, so the Sun outruns the khronon in the filter band;
- the same share for 600 km/s, a typical galaxy speed in the cosmic frame. Where a body outruns the band khronon, R
  tends to -kappa_F and the filtered phantom of the moving body is suppressed. That would bear on the galaxy rows. It
  is reported here and graded nowhere.

## 6. Controls (a failed control makes the word NOT EVALUABLE)

- **KM1:** v = 0 gives M = 1 exactly in every cell.
- **KM2 (sympy):** the full elimination of (Phi, chi, xi) with the member's L, the stated c and a = -i omega xi
  reproduces kappa_F and R above.
- **KM3:** the closed-form PV moments agree with a numerical symmetric-excision PV to 1e-6 at 20 random s, both
  signs.
- **KM4:** the radial quadrature on a Gaussian test integrand matches its analytic value to 1e-8.
- **KM5:** lambda_s = 1e3, a stiff clock, gives |M - 1| <= 1e-6.

## 7. MUTATE and Lean

- **MUTATE:** S_v is multiplied by a planted factor of 10. Every footing must then read MOVING-SUN PLANET LINES
  FAILED, since the static ratios are at least 0.057 and Saturn's 0.68 x 10 > 1. If it does not, the grading does not
  bite. Own output files.
- **Lean:** `MSP1.lean` re-derives each footing's word from (cells passing, 660). It must exit 0. `MSP1_MUTATE.lean`
  claims another word and must exit 1.

## 8. By hand, before any number

- **Band speed:** c_chi_band is about c sqrt(lambda_s / w), so v = 370 km/s outruns it for lambda_s below about 5e-7.
  That is about 70 % of the window's lambda_s range (1e-12 to 1.8e-4) by log width.
- **Supersonic cells:** R tends to -kappa_F off the resonance cone, S_v tends to 0 there, and the phantom tide shrinks.
  The PV over the cone adds O(kappa_F) log terms of either sign. Expected M is between about 0.2 and 1.3.
- **Subsonic cells:** M = 1 + O(kappa_F v^2 / c_chi_band^2).
- **MP2:** c_chi_inf >= v needs lambda_s >= K0 (v/c)^2, about 1.5e-6 kappa. This should pass in nearly every
  window cell, because lambda_s is mostly larger than kappa there.
- **Guess:** MOVING-SUN PLANET LINES MET IN PART on both footings. Most cells pass. Alt's Saturn (0.83 static) can
  fail wherever M > 1.2, and cells with lambda_s much smaller than kappa fail MP2.
- **Information expectation:** most of the window is supersonic in the band. The moving body's filtered phantom is
  then suppressed. That is a pointer for the galaxy rows: the law for moving galaxies is not on record (SFR1 A5).

## 9. What MSP1 does not do

- No nonlinear field solve for the moving Sun in the Galactic external field. The EFE anisotropy of the phantom is
  bounded by max(|M_zz|, |M_perp|), not computed.
- c is constant over the band. The Sun's own field is treated in frozen-Fourier as in SEF2.
- No time dependence beyond uniform motion, and no orbital averaging.
- It changes no G row. The galaxy pointer is information.
