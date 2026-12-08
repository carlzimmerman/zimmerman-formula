# ARM3 RESULT: could counted arms on PHANGS galaxies test the law? (power forecast, no arm counts used)

- Criteria `ARM3_CRITERIA.md`, committed alone first (486d633d0c). Script `arm3.py`, log `run_arm3.txt`, numbers
  `arm3.json`. Data (VizieR, downloaded 2026-12-08 on the owner's "Yes, download them", 164 KB, committed in
  `real_research/data/phangs_arm3/`): Leroy+2021 PHANGS-ALMA sample, Lang+2020 CO rotation curves. kappa = 1/2 FITTED.
  Footings never pooled. **Adopts nothing.**
- Process note: a unit slip (an extra factor 1e6 in m_H) was removed before the run; a constant factor cannot change
  sigma_s or any word.

## Words: **NOT EVALUABLE** for both samples (K3 fails); stage reading **UNPOWERED** for both

| sample | n | footing | sd(log b) | b range | corr(log m_H, log b) | forecast sigma_s (0.11 / 0.20 dex) | n for 0.35 |
|---|---|---|---|---|---|---|---|
| A (Querejeta spiral masks) | 14 | canonical | 0.031 | 1.06-1.34 | -0.30 | 1.00 / 1.82 | 115 |
| A | 14 | alt | 0.037 | 1.09-1.44 | -0.30 | 0.83 / 1.51 | 79 |
| B (all with a curve to 2.2 R_d) | 29 | canonical | 0.026 | 1.06-1.36 | -0.27 | 0.80 / 1.46 | 153 |
| B | 29 | alt | 0.032 | 1.09-1.46 | -0.27 | 0.67 / 1.21 | 105 |

- Measured rotation curves do break ARM2's tie: the correlation between the halo arm number and the law's boost falls
  from +0.96 to about -0.3. But two other limits remain.
- **The boost barely varies across these spirals.** At 2.2 disc scale lengths, PHANGS's massive spirals sit near y ~ 1,
  so the law's boost runs only 1.06 to 1.46 (sd of log b 0.03). Whole-number arm counts of 2 to 4 cannot resolve a
  few-percent galaxy-to-galaxy effect: about 100 to 150 galaxies would be needed at the optimistic 0.11 dex scatter.
- **Short curves.** Only 29 of 70 CO curves reach 2.2 R_d (41 stop short); of the 28 spiral-mask galaxies, 14 pass.
- **Whole numbers bias the fit (K3).** Synthetic counts made the law's way return s = +0.71 (target -1), the halo's way
  +1.72 (target 0), sd about 0.9: rounding to 2-4 arms distorts log N. A count-model fit (Poisson or ordinal) would be
  needed, not least squares on log N.
- Bracket information: the across-g form of the boost varies more (1.33 to 2.27); its sigma_s is 0.40 to 0.56 and it
  would need 29 to 48 galaxies, still unpowered here.

**Plainly:** galaxy-to-galaxy differences in arm number are a weak lever on the law in ordinary spirals, because the law's
boost hardly changes among them at the radius where arms form. The lever is real in low-acceleration discs, where the
boost is large and varied, but those discs are flocculent or armless, so they have no arms to count.

## Controls
K1 flat-curve kappa 2.2e-16 (1e-6) PASS; K2 inversion 1.2e-16, nu(1+L) 7.0e-11 PASS; **K3 FAIL** (above, on B; A
+2.67 / +3.60, information). MUTATE (nu(1 - L)): K2 0.98 FAIL as required, exit 1. Lean: `ARM3.lean` exit 0,
`ARM3_MUTATE.lean` (B claimed powered) exit 1.

## What the three arm lanes say together
ARM1 (S4G classes): UNPOWERED. ARM2 (counted arms from photometry alone): NOT EVALUABLE, the law's boost and the halo's
arm number collinear (0.96). ARM3 (PHANGS measured curves): NOT EVALUABLE, and UNPOWERED before K3. In every lane the
halo prediction overshoots the observed arms and the law's sits nearer, but the overall level carries the
swing factor X. An arm test of the law would need about 100+ spirals with counted arms, measured rotation curves reaching
2 to 3 disc scale lengths, and a count-model fit.

## Not covered (as frozen)
Arm counts themselves; gas profiles (Sun+2022); bars; dispersion beyond X; the screened theory's local terms.
