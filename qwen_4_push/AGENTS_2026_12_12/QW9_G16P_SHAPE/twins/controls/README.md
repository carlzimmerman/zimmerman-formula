# QW9_G16P_SHAPE · controls

The production run's controls K1-K8, all from `scripts/qw9_run.py` (`QW9_G16P_SHAPE_RUN.out`,
`QW9_G16P_SHAPE_results.json`). Frozen in `FROZEN_CRITERIA.md` §7.

| control | what it checks | canonical | alt | line | verdict |
|---|---|---|---|---|---|
| **K1** | law off (`a0 x 1e-8`): the phantom and the response vanish | 1.066e-8 / 1.495e-8 | 1.082e-8 / 1.558e-8 | 1e-6 | **PASS** |
| **K2** | R1 solve residual `||D rho_c - mu^2 V rho_ph|| / ||mu^2 V rho_ph||` | 6.804e-14 | 6.700e-14 | 1e-10 | **PASS** |
| **K3** | R1 reproduces QW6's committed M1 numbers | q 0.668248 (0.000 %), K_z 68.677 (0.000 %) | q 0.664038 (0.000 %), K_z 69.627 (-0.000 %) | 2 % | **PASS** |
| **K4a** | S1 reproduces QW6's exact field (the instrument in use) | 92.394 vs 92.39 (+0.005 %) | 96.977 vs 96.98 (-0.003 %) | 2 % | **PASS** |
| **K4b** | S1 vs the record's printed CFG514 `K_z` | 92.394 vs 90.0 (**+2.66 %**) | 96.977 vs 94.8 (**+2.30 %**) | 2 % | **MISS** (the record's own instrument gap; DEPARTURES D3) |
| **K5** | grid ladder f = 1.5 vs 2.0 for R1 | dq +0.772 %, dK_z -0.129 %, dV_c -0.086 % | dq +0.782 %, dK_z -0.148 %, dV_c -0.099 % | 2 % | **PASS** (max 0.78 %) |
| **K6** | footing tag: canonical vs alt differ | q 0.668248 vs 0.664038, |dq| 0.004210 | a0 tags 9.360324825027975e-11 / 1.1312035414413022e-10 | 1e-6 | **PASS** |
| **K7** | round construction: analytic q_rho = 1, quadrupole 0 | 1.000000 (grid 0.99688 / 0.99839), quad <= 0.00156 | 1.000000 (grid 0.99668 / 0.99819), quad <= 0.00166 | 0.05 | **PASS** |
| **K8** | R2/R3 reproduce QW7D's S3-SPH numbers | max dev 0.022 % | max dev 0.022 % | 2 % | **PASS** |

**K4 as frozen is unsatisfiable** (targets 2.66 % / 2.30 % apart against a 2 % line); the coherent split K4a/K4b is
printed above and in `REPORT.md` §6. The frozen tally is 7/8 with K4b the one miss; the lane's word is G16-OPEN, a
negative that claims no passing shape, and no number carrying it depends on K4.

**Twins' own controls** (same script, mutation undone): T1 base q_rho > 0.30 on both footings; T2 canonical tag
exact; T3 base source quadrupole >= 0.50 on both footings; T4 LC shape within 2 % of its own target on both
footings. All PASS; see `twins/MUTATE.md`.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
