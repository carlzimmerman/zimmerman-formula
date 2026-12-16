# QW27_LOCAL_DENSITY — REPORT

**Word: SURVIVES-ENVIRONMENT / SURVIVES-ENVIRONMENT** (canonical / alt), criteria `dbb86d6fd4`,
committed alone first (the frozen text is the gate word).

The QW24 satellite-quiescence lead (s_q) survives the group's large-scale environment: QW18's
F10 local group density and F11 log distance to the nearest larger group, added to QW26's full
Model A. Both environment covariates carry their own signal (z +9.0 and +10.1) — the group's
neighbourhood does enter the residual — and s_q is not absorbed by them (z +14.63, was +14.30).

## Numbers (canonical; alt identical to 4 decimals — footings differ by a constant in r)

| item | value |
|---|---|
| kept groups | 9,855; all covariates finite (s_q, gap, gr, cd, zc, lgr, F10, F11) |
| K0 (QW21 F4 reproduction) | +0.0655 / SE 0.0023 / z +28.42 / n 9854 — PASS |
| reprint of QW26 | Model S +0.0570 z +25.17; Model A +0.0539 z +14.30 (exact) |
| **Model E** (Model A + z(F10) + z(F11)) | s_E **+0.0543** / SE 0.0037 / **z +14.63** |
| in Model E: F10 | +0.0212 / z **+9.0** |
| in Model E: F11 | +0.0238 / z **+10.1** |
| K1 permutation of s_q (Model E, 200, seed 27) | z>=5 **0/200**, z>=3 1/200 — PASS |
| T1 twin (signal in orthogonalised z(F10)) | s_q z +0.04, w z +41.50 — BITES |

## Model E coefficients (canonical; identical alt)

lM −1.9101 (z −5.2), lM2 +0.0726 (+4.4), N −0.0116 (−6.9), logN +0.8623 (+19.6),
lgR +0.0241 (+9.8), lgR2 +0.0044 (+4.2), zc +0.0718 (+21.1), cd +0.0094 (+1.7),
gap +0.0053 (+1.1), gr +0.0058 (+1.4), **sq +0.0543 (+14.6)**, **F10 +0.0212 (+9.0)**,
**F11 +0.0238 (+10.1)**.

## One at a time (printed)

- Model A + F10: s_q +0.0538 (z 14.42); F10 +0.0141 (z +6.21)
- Model A + F11: s_q +0.0543 (z 14.39); F11 +0.0171 (z +7.35)
- F4 in Model E: +0.0280 (z +6.57)
- Spearman(s_q, .): F10 −0.091, F11 +0.193 (lgr +0.155, zc +0.341, cd −0.255, gap −0.101,
  gr +0.802, f4 +0.946)
- dose-response deciles of s_q, mean r: +0.2322 +0.3191 +0.3057 +0.3822 +0.4281 +0.3454
  +0.4129 +0.4703 +0.4438 +0.4347

## Reading

- **The group's large-scale environment does carry signal**: F10 (local density, 2 Mpc count)
  z +9.0 and F11 (nearest larger group) z +10.1 once s_q and the structure covariates are held.
  So the residual is not purely internal.
- **But s_q is not a restatement of them**: its coefficient goes from +0.0539 (Model A) to
  +0.0543 (Model E) — it does not move at all — and stays z +14.63. The correlation of s_q with
  the environment is weak (Spearman −0.091 and +0.193).
- The environment signals are dwarfed by s_q in this model (0.021 and 0.024 vs 0.054 dex per SD).
- The satellite-quiescence lead has now survived: the finder (QW21), the aperture (QW23), the
  central-vs-satellite split (QW24), the phase-space proxy (QW25), the structure covariates
  (QW26), and the local environment (QW27). It is a property of the group's own satellite
  population, not of its neighbourhood.

Information only: adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED;
footings never pooled.
