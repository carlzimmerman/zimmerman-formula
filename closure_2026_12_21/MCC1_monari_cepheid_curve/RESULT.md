# MCC1 RESULT: Monari's Gaia DR4 Cepheid curve on the sealed Milky Way rows

2026-12-21. Word: **MCC1-SCORED**. Information only; no gate word moves; adopts nothing. kappa = 1/2, 5.41 and L* FITTED. Footings never
pooled. Criteria 83ce5ecb25, committed alone first; not blind (their section 0). Scorers MWB1 and LFL1 unedited. Source: arXiv:2612.31334 v1.

**The curve is too high at 20 kpc for form B on canonical and for the fitted halo too; on alt it does not decide.** Against a *predicted* halo
(LFL1) it prefers the halo over form B on canonical and is level on alt.

| row (paper's reference fit) | canonical | alt |
|---|---|---|
| V(20 kpc) = 217.9 +- 2.8 | **BOTH EXCLUDED**: 4.7 sigma above form B (193.9..204.8), 3.8 above the fitted NFW | NOT DIAGNOSTIC: 2.1 above form B (200.9..212.0) |
| V_c(R0) = 230.8 +- 1.1 | NOT DIAGNOSTIC (inside form B; halo 2.8 sigma) | NOT DIAGNOSTIC (same) |
| LFL1 V(20), predicted halo 198.6..219.1 | **PREDICTED HALO PREFERRED** | LEVEL |
| LFL1 whole curve (information) | **PREDICTED HALO PREFERRED**, Delta -19.2 | LEVEL, Delta -1.5 |

- Curve and scalar routes give the same labels. With the paper's other (uniform) priors every V(20) and curve label is NOT DIAGNOSTIC / LEVEL.
- One FRAMEWORK-SUPPORTED label appears: V_c(R0) 226.1 with uniform priors, both footings, scalar route only. It is not the paper's reference fit,
  its R0 is 7.859 kpc, and it goes when 3 km/s of streaming is added. Not to be quoted as support.
- With 3 km/s of streaming added, canonical V(20) becomes NOT DIAGNOSTIC in MWB1 but LFL1 still prefers the predicted halo.
- Q5 caveat: only ten Cepheids have median radii beyond 19 kpc and four beyond 20. The paper's bands leave out the full streaming error.
- **Shape (information):** the fall from 13 to 19 kpc, slope -0.172 +- 0.035, matches form B on both footings (d 0.00 / 0.14) and the fitted NFW (0.16). The
  rise of 8 km/s from 10.5 to 13 kpc is missed by every smooth curve, form B and NFW alike (12.6 to 13.1 sigma): it is a local feature. So the tension
  is the overall height beyond 10 kpc, not the slope.

Mutations: M1 exit 1; M2 planted form B curve not excluded; M3 planted 10-sigma value BOTH EXCLUDED; M4 exit 1. Lean: 6 theorems, standard axioms; both
false twins fail. Files: `mcc1.py`, `mcc1_*.json`, `mcc1_mwb1.out`, `mcc1_lfl1.out`, `mcc1_shape.out`, `mcc1_MUTATE_M*.out`, `MCC1_LEAN*.lean`.

Never post: "Gaia DR4 Cepheids confirm form B", or "exclude it" without the footing and the ten-star caveat.
