# MSP1 RESULT: the planets' lines for a moving Sun on SEF2's cross-term floor window

Criteria: `MSP1_CRITERIA.md` (origin 3380cc9484), frozen and committed alone before any script or number. Code:
`msp1.py`; runs `run_msp1.txt`, `run_msp1_MUTATE.txt`; numbers `msp1.json` / `msp1_MUTATE.json`; certificate
`MSP1.lean` / `MSP1_MUTATE.lean` (from `msp1_lean.py`).

Information only: adopts nothing and changes no gate word. G8 is unchanged and no G row changes. kappa = 1/2, 5.41 and
ell FITTED. Footings never pooled. No particle. No fetch.

## Words (graded reading: c = w, v = 370 km/s)

| footing | word | cells passing | MP1 fails | MP2 fails |
|---|---|---|---|---|
| canonical | **MOVING-SUN PLANET LINES MET IN PART** | 637 of 660 | 23 | 0 |
| alt | **MOVING-SUN PLANET LINES MET IN PART** | 590 of 660 | 70 | 0 |

The by-hand guess (MET IN PART) was right. The by-hand reasons were partly wrong:
- **MP2 fails nowhere.** The F = 0 khronon is never outrun on the window.
- **The failures are not set by lambda_s much smaller than kappa.** They form one band in lambda_s, where the band
  khronon's speed c_chi_band is close to v (the resonance):
  - canonical: lambda_s = 3.16e-7 only (c_chi_band 304 km/s, M_zz = 1.629, Saturn 0.6811 x 1.629 = 1.109);
  - alt: lambda_s = 1.78e-7, 3.16e-7 and 5.62e-7 (c_chi_band 211 to 375 km/s, M = 1.23 to 1.54; Saturn's line is
    M <= 1.202).
- The surviving kappa and lambda_s ranges are the window's full ranges, with the band above removed. kappa (<= 1e-5)
  barely moves M. M is a function of lambda_s alone to the printed digits.

## M across the window (canonical; alt is similar)

| lambda_s | c_chi_band | M = max(\|M_zz\|, \|M_perp\|) |
|---|---|---|
| 1e-12 to 1e-10 | 1 to 5 km/s | 0.0002 to 0.012 |
| 1e-9 | 17 km/s | 0.074 |
| 1e-8 | 54 km/s | 0.38 |
| 5.6e-8 | 128 km/s | 0.94 |
| 1e-7 to 1.8e-7 | 171 to 228 km/s | 1.14 to 1.24 |
| **3.16e-7** | **304 km/s** | **1.63 (fails Saturn)** |
| 5.6e-7 to 1e-6 | 405 to 540 km/s | 1.29 to 1.12 |
| 1e-5 to 1.8e-4 | 1,700 to 7,200 km/s | 1.010 to 1.0006 |

- Subsonic cells reach M = 1 + O(kappa_F v^2 / c_chi_band^2), as expected by hand.
- Supersonic cells: well below the resonance, the moving Sun's filtered phantom tide is **suppressed**:
  - M < 1 in 331 of 660 cells;
  - M < 0.5 in 268 (canonical) and 288 (alt);
  - M < 0.1 in 192 on both footings.

## Information (not graded)

- **Band-khronon outrun share.** The share of window cells with v > c_chi_band is 0.605 at 370 km/s and 0.679 at
  600 km/s, on both footings. The by-hand estimate was about 70 %.
- **Other readings.**

  | reading | canonical | alt |
  |---|---|---|
  | c = 0.5, v = 370 km/s | 636 | 588 |
  | c = 1, v = 370 km/s | 635 | 586 |
  | c = w, v = 300 km/s | 637 | 614 |
  | c = w, v = 450 km/s | 636 | 588 |

  Every one of them reads MET IN PART. MP2 fails nowhere. The failing band follows c_chi_band ≈ v.
- **Radial grid halved on the worst cell:**
  - canonical M_zz 1.628795 -> 1.628890;
  - alt M_zz 1.538141 -> 1.537909;
  - M_perp unchanged.

  The PV log singularity at the resonance is resolved to about 1e-4.
- **Pointer for the galaxy and binary rows (graded nowhere, not computed).** In the supersonic half of the window, the
  moving body's filtered phantom is suppressed in this frozen-Fourier tidal estimate. The Sun's neighbourhood moves
  with the Sun at about 370 km/s through the cosmic frame, so local wide binaries and galaxies are moving systems too.
  If the same suppression holds for the phantom's monopole (the boost itself, a different k weight not computed
  here), then lambda_s ≲ 5e-8 would remove the boost that the window's static rows assumed. lambda_s ≳ 1e-6 keeps
  M - 1 below 0.12 (0.15 alt) at 370 km/s. This pointer reaches beyond the planets and is not a finding.

## Controls

All pass:
- **KM1:** v = 0 gives M = 1 to 0.0 in every window cell.
- **KM2:** sympy's full complex elimination of (Phi, chi, xi) with a = -i omega xi reproduces Phi(k,0) =
  rho/(1 - kappa_F) and 1 + R.
- **KM3:** the PV moments agree with symmetric excision to 6.1e-7 at 20 s, both signs.
- **KM4:** the Gaussian quadrature test agrees to 1.3e-16.
- **KM5:** lambda_s = 1e3 gives |M - 1| = 1.2e-10.

The SEF2 window was regenerated with SEF2's own stage B/C code: 660 cells per footing, as recorded.

## MUTATE: frozen requirement NOT MET

With S_v x 10, both footings read **MET IN PART (210 of 660)**, not FAILED as section 7 required.
- **Why:** the criteria assumed M ≈ 1, so that 0.68 x 10 > 1. In the 210 cells with lambda_s <= 1.78e-9 the
  suppression is M <= 0.115, so even x 10 keeps Saturn under its line.
- **What it shows:** the plant does flip 450 cells (MP1 fails 450), so the grading responds.
- **What it does not show:** the frozen requirement does not hold, and the mutant does not certify that the grading
  bites in the suppressed cells.

This is stated, not repaired. No planted factor was retuned.

## Departures

- **D1.** The first run failed KM1 on float rounding only: max |M - 1| = 7.3e-14, from algebraically equal terms
  grouped differently. No graded number was computed; the run stopped at the controls. The run is kept as
  `run_msp1_km1_rounding.txt`. The moving spectrum was regrouped as s0 + (moving terms), so v = 0 gives s0 term by
  term.
- **D2.** The first MUTATE run failed KM1 at 2.2e-16 because the control divided the plant back out (10x / 10). Kept
  as `run_msp1_MUTATE_km1_rounding.txt`. The controls now run unplanted.

  The graded run was repeated on the final code, and `run_msp1.txt` is byte-identical to the run before the change.
- **D3.** Section 2's T_zz carries "F-weighted". Read as: S itself carries F through kappa_F, with radial weight
  k^2 dk (phi_N ~ 1/k^2 times k_i k_j times d^3k). No extra F factor.
- **D4.** The PV moments use t = 1/s = k^2 v^2 K / V, with the series for |t| < 0.05, so that v = 0 and a stiff clock
  give t = 0 exactly. This is algebraically the criteria's closed form (KM3).

## Lean

`MSP1.lean` re-derives each word from (cells passing, 660):
- 637 -> 1 (MET IN PART);
- 590 -> 1.

`lean MSP1.lean` exits 0. `MSP1_MUTATE.lean` claims other words and exits 1. Word arithmetic only.

## Limits

- This is a frozen-Fourier estimate, not a field solve.
- c is constant over the band.
- The EFE anisotropy is bounded by max(|M_zz|, |M_perp|), not computed.
- No orbital averaging, and no time dependence beyond uniform motion.
- The failing band is one lambda_s grid row on canonical, so its width is set by the grid (quarter-decade).
- MSP1 changes no G row. The galaxy and binary pointer is information.
