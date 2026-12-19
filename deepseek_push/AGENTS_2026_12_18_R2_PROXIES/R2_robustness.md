# R2 — more robustness: proxies, curvature, measurement error, block bootstrap

Lane `deepseek_push/AGENTS_2026_12_18_R2_PROXIES`; script `r2_robustness.py`; output
`r2_robustness.json`. Information only; no gate word. Same estimator and 153 rows as R1.

## Alternative surface-density proxies (slope of log10 a0_eff on log10 proxy)

| proxy | n | slope ± se | Pearson r | corr with SBeff |
|---|---|---|---|---|
| SBeff (baseline) | 153 | +0.1312 ± 0.0345 | +0.296 | 1 |
| SBdisk (disk central SB, master) | 153 | +0.1349 ± 0.0385 | +0.274 | 0.685 |
| Mb/(2π R_eff²) | 153 | +0.1741 ± 0.0455 | +0.297 | 0.947 |
| Sigma_b (data_v3) | 153 | +0.0813 ± 0.0687 | +0.096 | 0.535 |
| MHI/(π R_HI²) (gas surface density) | 149 | −0.0973 ± 0.1982 | −0.040 | −0.141 |

The stellar surface-brightness proxies agree (0.13–0.17); the gas surface density carries no
signal (−0.10 ± 0.20, r −0.04, and anti-correlated with SBeff at −0.14); the lab's own
`Sigma_b` proxy gives a weaker +0.081 ± 0.069 (corr 0.53 with SBeff).

## Curvature / shape

- Quadratic term in log SBeff: c2 = −0.090 ± 0.054 (1.7σ) — no significant curvature.
- Tertile slopes (n 51 each): [0.73–1.53] +0.193 ± 0.230; [1.53–2.54] −0.084 ± 0.145;
  [2.56–3.43] +0.221 ± 0.149 — not monotone; individual tertiles too noisy (se 0.15–0.23) to
  resolve shape. (Quartile *means* are monotone: 0.644/1.030/1.061/1.203 — SB4.)

## Measurement error

From the master e_L[3.6]/L (mean 0.025, max 0.175), with R_eff treated exact:
var(log10 SBeff) = 0.584, var(error) = 2.7e-4, reliability λ = 0.99954. Attenuation-corrected
slope = 0.13131 ± 0.03454 (vs 0.13125 ± 0.03452) — **negligible**; measurement error cannot
explain or hide the slope.

## Resampling

- Block bootstrap by distance-method class (fD): 95% CI [0.0633, 0.1976].
- Block bootstrap by Hubble-type bins: 95% CI [0.0661, 0.1980].
- (Plain bootstrap from R1: [0.0598, 0.1961] — unchanged.)
- Partial correlation log a0_eff vs log SBeff controlling log Mb: r = 0.313.

## Reading

The slope is a *stellar*-surface-brightness phenomenon (SBdisk and Mb/2πR_eff² agree, gas
density does not), survives an errors-in-variables correction (which is negligible), shows no
significant curvature, and is stable under block resampling. The only weak proxy is the lab's
Sigma_b (+0.081 ± 0.069, n.s.) which is only 0.53 correlated with SBeff; the tertile slopes are
too noisy to constrain the shape.
