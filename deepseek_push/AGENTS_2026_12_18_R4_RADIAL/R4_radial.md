# R4 — anatomy of the radial gradient, and a candidate confound for the SBeff slope

Lane `deepseek_push/AGENTS_2026_12_18_R4_RADIAL`; `r4_radial.py`, `r4_radial.json`.
Information only; no gate word; footings never pooled.

152 galaxies (CamB is excluded here: only 3 rotmod points give a0_eff > 0; R3 included it).
Per galaxy: sR = within-galaxy OLS slope of log10 a0_eff on log10 R (all a0_eff>0 points);
sSB = slope on log10(SBdisk+SBbul) for its SB>0 points; sSBR = slope of log10 SB on log10 R.

## The gradient

| quantity | value |
|---|---|
| mean sR | **+0.2328 ± 0.0581** per dex (SD 0.716; median 0.242) |
| sign | 59.2 % positive; sign-test p = 0.028 |
| mean sSB (per-galaxy, SB>0 pts, n 151) | −0.101 ± 0.030 |
| mean sSBR | −2.398 ± 0.092 |

Correlations of sR: log Mb **−0.244** (p 0.0024), T +0.173 (p 0.033), log SBeff −0.093 (p 0.25),
fg +0.025 (n.s.). By subset: low-SBeff half +0.305 ± 0.088, high-SBeff half +0.160 ± 0.076;
Q==1 +0.165 ± 0.067; T≥7 +0.346 ± 0.087; T≤3 +0.093 ± 0.115.

(note: the per-galaxy unweighted mean sSB = −0.101 is a different statistic from CL3's pooled
within-galaxy fixed-effect slope −0.0070 ± 0.0062; both use the SB>0 points.)

## The candidate confound

Median radius **rmed correlates with log SBeff: r = +0.566** (slope 0.288 dex/dex): high-SBeff
galaxies are bigger (mean rmed 0.99 vs 0.56 kpc in the low half).

- Median-based SBeff slope (n 152): +0.0820 ± 0.0387. (R3's +0.1007 ± 0.0402 includes CamB —
  SBeff 7.89, la_med −1.503 — whose leverage adds the 0.019.)
- Use each galaxy's own sR to move its median to the common radius rmed = mean:
  la_corr = la_med − sR·(rmed − r̄) → slope **+0.0042 ± 0.0475**: the correction removes the
  whole slope.
- Reason: mean correction term is −0.123 in the low-SBeff half vs −0.005 in the high half.
- (outer−median) correlates with sR (r 0.56, p 4.6e-14), mean −0.017 dex.
- Splitting by sign of sR: sR<0 → slope +0.056 ± 0.049 (n 62); sR≥0 → +0.096 ± 0.056 (n 90).

## Status — flagged, not resolved

This is a **candidate confound, not a result**: sR is noisy per galaxy (4–70 points), the
common-radius correction is a regression-calibration step (noisy regressor), and the radial
gradient itself may be an estimator/mass-model artefact. If it survives scrutiny, the SBeff
anomaly's carrier would be "a0_eff evaluated at different physical radii" rather than a
surface-brightness response. Adjudication is a separate lane (R5 planned).
