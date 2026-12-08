# ARM3: could counted arms on PHANGS galaxies test the law? A power forecast (criteria, frozen before any ARM3 number)

Owner, 2026-12-08: "Build the forecast", then "Yes, download them". Downloaded 2026-12-08 into
`real_research/data/phangs_arm3/`: Leroy+2021 PHANGS-ALMA sample (VizieR J/ApJS/257/43 `galaxies`, 28 KB) and
Lang+2020 CO rotation curves (J/ApJ/897/122 `table1` 9 KB, `tabled1` 126 KB). **No arm counts are used or read**: this
lane forecasts whether a future count could decide. Kappa = 1/2 FITTED. Footings never pooled. Adopts nothing.

## What is forecast
ARM2's X-free fit, log N = alpha + beta log m_H + s log b (halo s = 0, law s = -1), failed because b and m_H both came
from photometry (correlation 0.96). Here kappa comes from MEASURED rotation curves. The question: on the galaxies
where arm counts could be had, is sigma_s small enough to tell s = -1 from s = 0?

## Inputs per galaxy (R = 2.2 lstar; lstar = Leroy's stellar scale length)
- Rotation curve: Lang tabled1. Kept if the curve reaches R (a point at >= R); kappa^2 = (2V/R)(V/R + dV/dR) from a
  straight-line fit to the 3 points nearest R. Otherwise dropped (counted).
- Sigma_d(R) = Sigma_* + Sigma_mol + Sigma_HI: Sigma_* = M*/(2 pi lstar^2) e^-2.2; Sigma_mol the same profile with
  M_H2 = 4.35 L_CO (Leroy logLCO, x Corr where given); Sigma_HI = 1.33 M_HI / (pi (1.5 r25)^2) (uniform). Galaxies
  without logMHI: HI set to 0 (counted). Bracket: stars only.
- m_H = kappa^2 R / (2 pi G Sigma_d) (X sits in alpha).
- **b (primary): from the measured field.** g = V^2/R at R; y solved from y nu(y) = g / a0 (the law's own g_N for a
  galaxy that obeys it); b = nu(1 + L). Bracket: b from the baryonic model g_N (Freeman disc for stars + H2, HI as a
  uniform sheet's enclosed mass / R^2), and the across-g form nu. Both footings, a0 = 9.3603e-11 / 1.1312e-10.
- Samples: **A** = the 28 Querejeta+2021 spiral-mask galaxies (the realistic count sample) that pass;
  **B** = every Leroy galaxy with a Lang curve that passes (the ceiling if every one had a count).

## Forecast and words (per sample, per footing)
sigma_s = sig sqrt[(X^T X)^-1]_ss, X = [1, log m_H, log b]; sig = 0.11 dex (ARM2's realised residual scatter of log N
about its fit, primary) and 0.20 dex (bracket).
- **POWERED**: sigma_s <= 0.35 (the -1 vs 0 gap at about 3 sigma) at sig 0.11 on both footings, primary inputs.
- **UNPOWERED**: otherwise. Beside: the n that would reach 0.35 at the same design, n x (sigma_s / 0.35)^2.
- Beside: n, sd(log b), corr(log m_H, log b), the b range, and every bracket.

## Controls
- K1: kappa^2 from a synthetic flat curve equals 2 V^2 / R^2 within 1e-6 relative.
- K2: y nu(y) = g / a0 inverted to 1e-10; nu(1+L) against a finite difference within 1e-6.
- K3: synthetic arm counts on sample B's design: N = round(c m_H / b) with sig 0.11, 200 draws (seed 20261208); the
  mean fitted s within 0.3 of -1, and for round(c m_H) within 0.3 of 0. Reported for sample A too (information).
  If K3 fails on B, the words read NOT EVALUABLE (the fitter cannot recover s on whole-number arm counts).
- MUTATE (`arm3.py --mutate`): b = nu(1 - L) must FAIL K2 -> exit 1.

## By-hand expectation (before any number)
Sample A about 18 to 24 galaxies; measured kappa should loosen the b-m_H tie (correlation maybe 0.5 to 0.8); sigma_s
near 0.4 to 0.8 for A: UNPOWERED likely; B (about 50) near 0.3 to 0.5. Low confidence.

## Lean
`decide` on sigma_s x 1000 against 350 for both samples and footings; MUTATE file that must fail.

## Not covered (stated)
Arm counts themselves; gas profiles (Sun+2022 not downloaded); bars (strong in many PHANGS galaxies, they drive
arms); stellar dispersion beyond X; the screened theory's local terms.
