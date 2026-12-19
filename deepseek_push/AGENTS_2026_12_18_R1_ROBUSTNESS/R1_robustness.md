# R1 — robustness of the SPARC SBeff slope

Lane `deepseek_push/AGENTS_2026_12_18_R1_ROBUSTNESS`. Script `r1_robustness.py`, outputs
`r1_robustness.json`. Information only; no gate word; footings never pooled.

Estimator: the record's form-B inversion on the 153 pinned SPARC rows (data_v3.json canonical):
y = yN, R = gobs/g_B, nu = (1+sqrt(1+4/y))/2, a0_eff/a0 = y R nu (R nu − 1); dependent variable
log10(a0_eff/a0), regressor log10 SBeff (SPARC master). Baseline OLS: **+0.1312 ± 0.0345**
(n 153, r² 0.087) — reproduces SB4.

## Estimator / method robustness

| test | value |
|---|---|
| OLS slope ± se | +0.1312 ± 0.0345 (n 153) |
| bootstrap 95% CI (4000 resamples) | [0.0598, 0.1961] |
| Spearman rho | +0.294, p = 2.2e-4 |
| Kendall tau | +0.203, p = 2.0e-4 |
| Theil–Sen slope (95% CI) | +0.1277 [0.0606, 0.1947] |
| permutation p (two-sided, 4000) | < 2.5e-4 (0 of 4000 exceed) |
| 5% winsorized y | +0.1069 ± 0.0283 |
| old a0-line estimator (labelled) | +0.1220 ± 0.0326 |
| alt footing (form-B) | identical to canonical (0.1312; the form-B ratio is footing-invariant) |
| joint log SBeff + log Mb | SBeff +0.2302 ± 0.0571, lMb −0.0993 ± 0.0459 |

## Leave-one-out

Full range: [0.1197, 0.1398] — no single galaxy moves the slope by more than 0.012. Most
influential: UGC07577 (0.1197), CamB (0.1211), UGC11914 (0.1230), UGC09992 (0.1242),
ESO444-G084 (0.1382), UGC02916 (0.1398).

## Subsamples (OLS slope ± se)

| subset | n | slope ± se |
|---|---|---|
| all | 153 | 0.1312 ± 0.0345 |
| Q == 1 (high quality) | 93 | 0.1022 ± 0.0397 |
| Q == 2 | 60 | 0.1412 ± 0.0627 |
| fD == 1 (Hubble flow) | 83 | 0.1643 ± 0.0434 |
| fD == 2 (TRGB) | 39 | 0.1584 ± 0.0945 |
| exclude UMa (fD == 4) | 127 | 0.1622 ± 0.0389 |
| gas-rich (fg > 0.5) | 70 | 0.2036 ± 0.0800 |
| fg ≤ 0.5 | 83 | 0.0946 ± 0.0560 |
| T ≤ 3 (S0–Sb) | 27 | 0.1372 ± 0.2278 |
| T ≥ 7 (Sd–Im) | 79 | 0.3642 ± 0.1008 |
| low-SBeff half | 75 | 0.4530 ± 0.1307 |
| high-SBeff half | 78 | 0.0617 ± 0.0834 |
| drop 5% lowest SBeff | 145 | 0.1186 ± 0.0366 |
| drop 5% highest SBeff | 145 | 0.1255 ± 0.0378 |

## Reading

- The slope is not a tail artefact: winsorizing 5% leaves 0.107 ± 0.028; dropping the 5%
  lowest or highest SBeff leaves 0.119 / 0.125.
- It is carried by the **low-SBeff half** (0.453 ± 0.131) and late types (T ≥ 7: 0.364 ± 0.101)
  — in the high-SBeff half alone it is 0.062 ± 0.083 (n.s.).
- It is not an UMa artifact — excluding UMa makes it **larger** (0.162 ± 0.039); UMa's own
  negative slope (−0.040 ± 0.074) pulls the full-sample value down.
- Quality cut Q == 1 weakens it to 0.102 ± 0.040 (z 2.6); Q == 2 gives 0.141 ± 0.063.
- Non-parametric measures agree: Spearman rho 0.294 (p 2.2e-4), Kendall tau 0.203 (p 2.0e-4),
  Theil–Sen 0.128, permutation p < 2.5e-4.
- Footing-invariance confirmed (alt form-B identical).

Bottom line: the slope is robust to estimator choice, rank vs OLS, interpolation, outlier
winsorization, leave-one-out, and sample cuts — with the single caveat that the Q == 1
high-quality subset is lower (0.102 ± 0.040) and the high-SBeff half is consistent with zero.
