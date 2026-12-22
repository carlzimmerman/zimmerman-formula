# D2: independent repeat of the disc-strength fit (set A only, 2026-12-21)

**Verdict: confirmed.** Clean discs reject A = 1 by 4 to 8 resampled errors in every version tried. Beyond two disc lengths A = -1.40 +- 0.24 without the gas layer and -0.98 +- 0.25 with it.
Not confirmed: that clean discs reject A = 1 *inside* two lengths by themselves. That part rests on two or three galaxies.
Information only. kappa = 1/2 stays FITTED. a0 is free here; units 1e-10 m/s^2.

## 1. My numbers (own code, fitted before the lead's fit files or the brief were opened)
Errors: 1000 resamplings of whole galaxies. dL = (-2 ln L at A = 1) - (at A = 0), a0 refitted at each; positive favours the round relation.
Noise 1: 15 per cent, correlation 0.98 per point. Noise 2 (my choice): 10 per cent correlated over two disc lengths plus 3 per cent independent.

| sample (galaxies / points) | thin gas, noise 1 | thin gas, noise 2 | layer + random motion, noise 1 | same, noise 2 |
|---|---|---|---|---|
| all radii (56 / 1114) | -0.24 +- 0.31, dL +120 | +0.08 +- 0.33, +49 | -0.07 +- 0.29, +100 | +0.27 +- 0.30, +30 |
| beyond 2 Rd (55 / 588) | **-1.40 +- 0.24, +77** | -1.08 +- 0.37, +36 | **-0.98 +- 0.25, +64** | -0.67 +- 0.36, +29 |
| clean (56 / 927) | **-0.81 +- 0.28, +136** | -0.56 +- 0.28, +74 | **-0.55 +- 0.29, +119** | -0.30 +- 0.30, +61 |
| inside, i <= 65 (35 / 339) | -0.29 +- 0.44, +33 | -0.33 +- 0.43, +24 | -0.19 +- 0.42, +30 | -0.21 +- 0.43, +23 |
| inside, i > 65 (21 / 187) | +1.22 +- 0.24, -37 | +1.38 +- 0.23, -32 | +1.23 +- 0.24, -38 | +1.39 +- 0.22, -33 |

In the last row a0 sits at or near the top of the tables (2.025), so it is not a clean measurement. For clean and beyond the best a0 is 0.94 to 0.98 (thin) and 1.30 to 1.35 (layer), noise 1.
Three points of UGC01281 were dropped: the net pull there is outward and the table is empty.
Simulated speeds with A = 0 and A = 1 (six sets each) give back -0.03 and 1.01 (clean), -0.05 and 0.96 (beyond), 0.03 and 1.07 (inside).

**Galaxies that pull most** (shift each causes; layer, noise 1), and the refit without the three:
- Clean: UGC00731 -0.23, UGCA442 +0.11, UGC02259 -0.08. Without: -0.32 +- 0.20, dL +66. Thin gas: -0.57 +- 0.20, +78. Noise 2 with layer: -0.02 +- 0.22, +29.
- Beyond: UGC00731 -0.16, NGC3741 +0.12, IC2574 +0.10. Without: -1.08 +- 0.17, +52. Thin gas: -1.52 +- 0.16, +62.
- Inside, i <= 65: UGC00731 -0.36, UGC02259 -0.20, UGC06917 +0.10. Without: **+0.36, only +4**. This sample alone decides nothing.
- Inside, i > 65: IC2574 +0.17, IC4202 -0.13, NGC3198 -0.07. Without: +1.37, -26. All radii: IC2574, UGC00731, UGC02259; without: +0.03, +62.

Beyond two lengths, split at 65 degrees (layer): -1.26 +- 0.22 below, -0.53 +- 0.45 above. Only points with |T| < 0.1 dex: clean -0.60 +- 0.28, dL +69.

**Gas layer.** Surface density from a non-negative fit to the gas pull; field by Hankel transforms with a flaring Gaussian layer. Tests: thin exponential disc within 0.08 per cent of peak; thickened Kuzmin disc against its closed form, within 1.4 per cent of the change; flaring layer against direct ring sums, within 0.03 per cent of peak.
Thickness alone moves clean by +0.06 and beyond by +0.09; random motion does the rest. At 8 / 12 km/s: clean -0.64 / -0.45, beyond -1.13 / -0.82.

## 2. Comparison with BRIEF.md section 2 (layer in, ripple factor free)
| sample | lead | mine | mine with all the lead's pieces, ripple 1 / 0.5 |
|---|---|---|---|
| clean | -0.21 +- 0.29, dL 61 | -0.55 +- 0.29, 119 | -0.29 +- 0.29, 76 / -0.34, 80 |
| clean inside | +0.25 +- 0.45, 7 | -0.19 +- 0.42, 30 | +0.09 +- 0.42, 15 / +0.08, 15 |
| beyond | -0.91 +- 0.26, 51 | -0.98 +- 0.25, 64 | -0.76 +- 0.27, 47 / -0.78, 48 |

Two gaps exceed 0.3 (clean 0.34, inside 0.44). One piece at a time in my code, change of A (clean / inside / beyond):
- Lead's layer (rounder vertical pull; tracer spread as well as source): +0.16 / +0.15 / +0.24. Largest piece.
- Mass-to-light gradient: +0.10 / +0.16 / -0.03. Lead's point selection: +0.07 / +0.05 / +0.03. H0 shift: 0.00 / +0.03 / +0.01.
- Beams (the lead's matrices, not re-derived here): -0.09 / -0.11 / -0.05. Ripples halved: -0.03 / +0.06 / -0.02. Neither explains the gap.

With all of them the gaps fall to 0.08, 0.16 and 0.15. The remaining dL difference (76 against 61, clean) is not traced; I fit ln V, the lead fits V.

## 3. Mistakes and undeclared choices (line numbers of the files as read today; found by reading, not by rerunning the lead's code)
Lead's side; none changes the verdict:
- `s39_fit.py` 34, 38-39: above a0 = 2.025 the table value is frozen but its slope in a0 is still passed to the fitter. It touches the edge-on inside sample, whose a0 ends at the 2.40 cap of line 94. Do not quote its +1.6 as a measurement.
- Not stated in brief section 2: Hubble-flow galaxies get +4 per cent in speed for H0 = 67.4 (`../SHO38_real_beams/s38_core.py` 17, used in `s39_fit.py` 43); points with |T| > 0.3 dex are dropped (`s38_core.py` 24); points of beam class X are dropped (`s39_fit.py` 27, 29).
- `s39_ord.py` 17: the layer is held by Newton's disc pull plus a ROUND extra field. In the action the extra field also follows the disc and thins the layer; that moves my A by -0.11 (clean) and -0.16 (beyond). The lead's choice favours A = 1, so the rejection is safe.

My side: `d2_step4.out`, lines "grad", used a gradient that kept falling beyond three lengths; superseded by `d2_ablate.out`. My a0 cannot pass 2.025; for clean and beyond the best a0 at A = 1 is 0.90 to 1.30, so this matters only for inside, i > 65.

## 4. Cautions
The clean sample leaves out the 21 discs whose inner parts prefer A = 1. With them (all radii) A = 1 is still rejected, by 3.7 errors with the layer and 2.4 with noise 2. Set B was not used.
Rerun in order: d2_step1, d2_gas, d2_step2, d2_mock, d2_step4, d2_ablate, d2_robust (python3, no arguments).
