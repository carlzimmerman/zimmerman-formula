# R3 — point-level robustness: does the SBeff slope depend on the outermost-point estimator?

Lane `deepseek_push/AGENTS_2026_12_18_R3_POINTWISE`; `r3_pointwise.py`, `r3_pointwise.json`.
Information only; no gate word; footings never pooled.

For every one of the 153 baseline galaxies the form-B inversion was applied at **every** rotmod
radius: a0_eff/a0 = y·x·(x−1), y = g_bar/a0, x = g_obs/g_bar (g_bar² from Vgas² + 0.5 Vdisk² +
0.7 Vbul² — the audit's CL3 convention), then summarised per galaxy (median, mean) and regressed
on log SBeff exactly as the record (outermost point) was.

## SBeff slope with different per-galaxy a0_eff summaries

| per-galaxy summary | n gal | slope ± se | Spearman rho (p) |
|---|---|---|---|
| outermost point (the record row) | 153 | +0.1312 ± 0.0345 | 0.294 (2.2e-4) |
| mean of log10 a0_eff over all points | 153 | +0.1256 ± 0.0420 | 0.191 (0.018) |
| median of log10 a0_eff over all points | 153 | +0.1007 ± 0.0402 | 0.161 (0.047) |

- Median vs outer: mean difference +0.013, SD of the difference 0.21, corr 0.84.
- The slope survives using the median or mean across radii (0.101 ± 0.040, z 2.5; 0.126 ±
  0.042, z 3.0), slightly weaker than the outer-point value.
- Points used: 2974 with a0_eff > 0 (3168 total rotmod points).

## A radial gradient (new)

Within-galaxy slope of log10 a0_eff on log10 R: mean **+0.234 ± 0.059** per dex (n 153; SD
across galaxies 0.73). a0_eff tends to **rise outward** within a galaxy, so the outer-point
estimator sits systematically high relative to the median (mean +0.013 dex).

This is not the CL3 local-SB result: CL3's within-galaxy fixed-effect slope on
log10(SBdisk+SBbul) is −0.0070 ± 0.0062 (SB>0 points), while the R-trend is positive. SB and R
are not interchangeable within a galaxy (the rotmod SB columns are zero at the outer points,
where the a0_eff points are still positive), and the radial gradient is not a local-density
signature.

## Reading

The SBeff slope does not depend on the outermost-point estimator: it is +0.10 to +0.13 with the
median, mean, or outer-point summary of a0_eff (z 2.5–3.8). The data carry an additional
within-galaxy radial gradient of a0_eff (+0.234 ± 0.059 per dex R) worth its own look; it moves
the estimator but not the sign or significance of the SBeff relation.
