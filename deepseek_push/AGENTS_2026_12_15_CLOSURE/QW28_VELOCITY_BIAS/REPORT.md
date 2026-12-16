# QW28_VELOCITY_BIAS — REPORT

**Word: BIAS-WRONG-SIGN / BIAS-WRONG-SIGN** (canonical / alt), criteria `bf18041dc2`, committed
alone first.

The one remaining measurement-level explanation of the QW24 satellite-quiescence lead is ruled
out, and in the opposite direction: **inside the same group the quiescent satellites are
kinematically COLDER than the star-forming ones** (mean D = −0.0873, z −16.58; i.e. rms velocity
ratio ~0.82), so a quiescent-rich group's dispersion is lowered, not inflated, by its own member
mix. Adding D to QW27's Model E does not absorb s_q.

## Numbers (canonical; alt identical to 4 decimals)

| item | value |
|---|---|
| kept groups | 9,855 |
| "both" groups (n_q >= 3 and n_sf >= 3 survivors) | **2,723** (27.6%) |
| D = log10(rq / rs) | mean **−0.0873**, median −0.0940; p5/25/50/75/95: −0.5610 −0.2608 −0.0940 +0.0827 +0.4074 |
| Spearman(s_q, D) | −0.0328 |
| **G-A** mean D, jackknife SE (164 pixels), z | −0.0873, 0.0053, **−16.58 → QUIESCENT-COLDER** |
| K0 (QW21 F4 reproduction) | +0.0655 / 0.0023 / z +28.42 / n 9854 PASS |
| reprint Model E (full) | s_E +0.0543 / 0.0037 / z +14.63 (exact) |
| Model E on the "both" rows (baseline) | s_q +0.0884, z +13.09 (n 2723) |
| **Model B** = Model E + z(D) (n 2723) | s_q **+0.0857** / SE 0.0066 / **z +13.01**; z(D) **−0.0125, z −3.68** |
| K1 permutation of s_q in Model B (200, seed 28) | z>=5 0/200, z>=3 0/200 PASS |
| T1 twin (signal in orthogonalised z(D)) | s_q z +0.39, w z +12.41 BITES |

Printed: F4 in Model B +0.0518 (z +5.26), z(D) −0.0178 (z −5.02).

## Model B coefficients (canonical; identical alt)

lM −0.9479 (−1.0), lM2 +0.0320 (+0.7), N −0.0077 (−3.4), logN +0.7063 (+8.6),
lgR +0.0237 (+4.7), lgR2 +0.0067 (+1.9), zc +0.0757 (+11.5), cd +0.0086 (+1.0),
gap +0.0066 (+0.8), gr −0.0030 (−0.5), **sq +0.0857 (+13.0)**, F10 +0.0175 (+5.4),
F11 +0.0112 (+2.8), **D −0.0125 (−3.7)**.

## Reading

- **Within a group, quiescent satellites move slower than star-forming ones** (rms ratio 10^−0.087
  ≈ 0.82 on the 27.6% of groups with ≥3 of each). A tracer velocity bias in the sense needed to
  explain the lead would require quiescent satellites to be *hotter*; it is the other way round.
- **Adding z(D) does not absorb s_q**: the both-row baseline s_q is +0.0884 (z +13.09); in
  Model B it stays +0.0857 (z +13.01). The coefficient on D is negative (−0.0125, z −3.68) —
  a weak independent signal with the opposite sign.
- So the satellite-quiescence lead is not a colour-dependent velocity bias of the tracer
  population. It has now survived: gas (QW20), old-population M/L (QW20), the finder (QW21),
  aperture (QW23), the central/satellite split (QW24), the phase-space proxy (QW25), the
  structure covariates (QW26), the local environment (QW27) — and the tracer velocity bias (QW28).
- What remains open is the physical identity of the second argument (an environment/age-carried
  scalar in the interpolation; the record's B2 door). It is not a gate row.

Information only: adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED;
footings never pooled.
