# QW26_STRUCTURE_CONTROLS — REPORT

**Word: SURVIVES-STRUCTURE / SURVIVES-STRUCTURE** (canonical / alt), criteria `26b433bbfc`,
committed alone first (the frozen text is the gate word).

The QW24 satellite-quiescence lead (s_q: satellite quiescent fraction of a group) survives the
structural covariates the reduced QW21 Part A specification omits: the group's projected size
(lgR, lgR^2), its centre redshift zc, and — added on top — central dominance cd, magnitude gap
gap and the mean colour gr.

## Numbers (canonical; alt identical to 4 decimals — footings differ by a constant in r)

| item | value |
|---|---|
| kept groups (500 kpc, N_ap>=5, 50-1500 km/s, mock rule) | 9,855; regime cut keeps 9,854 |
| non-finite covariate | 0 (s_q, gap, gr, cd, zc, lgr all finite) |
| K0 (QW21 F4 reproduction) | +0.0655 / SE 0.0023 / z +28.42 / n 9854 — PASS |
| **Model S** (CTL + lgR + lgR^2 + zc + s_q) | s_S **+0.0570** / SE 0.0023 / **z +25.17** |
| **Model A** (Model S + cd + gap + gr) | s_A **+0.0539** / SE 0.0038 / **z +14.30** |
| K1 permutation of s_q (Model A, 200, seed 26) | z>=5 **0/200**, z>=3 **0/200** — PASS |
| T1 twin (signal in orthogonalised lgR) | s_q z +1.56, lgR z +44.23 — BITES |

## Coefficients

Model S: lM -2.1199 (z -5.6), lM2 +0.0832 (z +4.9), N -0.0104 (z -7.2), logN +0.8181 (z +22.0),
**lgR +0.0282 (z +11.7)**, lgR2 +0.0051 (z +5.1), **zc +0.0658 (z +23.2)**, sq +0.0570 (z +25.2).
Model A adds: cd +0.0089 (z +1.6), gap +0.0054 (z +1.1), gr +0.0072 (z +1.7).

Spearman(s_q, .): lgr +0.155, zc +0.341, cd -0.255, gap -0.101, gr +0.802, f4 +0.946.

One at a time (s_q coefficient, its z; the covariate's z):
- + lgR: s_q +0.0688 (z 30.78); lgR z +15.40
- + zc:  s_q +0.0583 (z 25.76); zc z +25.81
- + cd:  s_q +0.0688 (z 31.03); cd z -5.95
- + gap: s_q +0.0726 (z 33.18); gap z -1.11
- + gr:  s_q +0.0664 (z 17.38); gr z +2.20

Printed only: F4 in Model S +0.0492 (z 20.54), in Model A +0.0280 (z 6.48); dose-response
(deciles of s_q, mean r): +0.2322 +0.3191 +0.3057 +0.3822 +0.4281 +0.3454 +0.4129 +0.4703 +0.4438 +0.4347.

## Reading

- The quiescent-fraction residual is itself a function of group size and redshift (lgR z 11.7,
  zc z 23.2 in Model S; both are strong covariates of r) — with them controlled s_q falls from
  +0.0729 (QW25 a) to +0.0570 but stays z +25.17.
- Adding central dominance, magnitude gap and mean colour (0.80 correlated with s_q) reduces it
  to +0.0539, z +14.30 — still far above 5 on both footings.
- The colour covariate's own coefficient is weak (z +1.7) once s_q is in the model: the
  information sits in the satellite quiescent fraction, not the mean colour per se.
- Information only: adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED;
  footings never pooled.
