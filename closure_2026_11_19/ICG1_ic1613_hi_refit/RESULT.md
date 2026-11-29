# ICG1 RESULT: IC 1613's HI kinematics re-derived from the LITTLE THINGS cube. Frozen word NO VERDICT (KA1 fails). Every curve and inclination the data allow still reads 0.40 to 0.88 dex below form B. Form B needs i of about 11 deg. Newton reads -0.10.

2026-11-19. TEST lane under `FROZEN_CRITERIA.md` (sha256 in `FROZEN_CRITERIA.sha256`, written before any script), with
amendments A1-A7 in `AMENDMENTS.md`. The lane is not blind (LGJ1, FN4a and Oh 2015 were read first). It adopts nothing,
relabels no lane and changes no scorecard word. kappa = 1/2 FITTED; not theory closed. Cold dark energy is a gravitating
field component, never a particle. Footings canonical / alt, never pooled. Form B: no external field. Not committed
(lane rules).

## Words (frozen rule)

**NO VERDICT on both footings, and for Newton and MOND too: KA1 FAILS.** On mock velocity fields carrying a smooth
5 km/s non-circular field (60" correlation; the measured harmonic amplitude here is A_nc ~ 7 km/s median), the tilted-ring
fit returns i 70 for a true 48 and i 36 for a true 20. The formal chi2 intervals are only 1-3 deg wide. On noise-free
mocks the same code recovers 47.8 / 21.8 (`icg1_ka1_diag.out`), so the code is exact. The velocity field itself cannot pin
i to better than about +-20 deg. KA2 (Oh reproduction) PASSES, KA3 (3D mock) PASSES, KA4 (LGJ1 law copy, 4e-4) PASSES.

Read without the KA1 gate, the numbers would read **STILL FAILS LOW, not FRAGILE**: no bracket brings D+2s above 0.

| curve (GH velocity field unless noted) | i | B can Delta, s, D+2s | B alt Delta | Newton | MOND |
|---|---|---|---|---|---|
| PRIMARY: fit F, i free, AD from 3D sigma | 47.0 | -0.802, 0.057, -0.689 | -0.839 | -0.100 +- 0.097 | -0.850 |
| low edge of the frozen "permitted" union | 20 | -0.459, 0.124, -0.212 | -0.496 | | |
| 3D cube curve at its own best i (F geometry) | 20 | -0.402, 0.064, -0.275 | -0.438 | | |
| release robust moment-1, own best fit | 22 | -0.607, 0.130, -0.347 | -0.644 | | |
| LGLBS 30" moment-1 (VLA C+D+GBT) | 32 | -0.471, 0.034, -0.403 | -0.508 | | |
| Oh geometry, i 48 / i 35 | 48 / 35 | -0.789 / -0.666 | -0.826 / -0.702 | | |
| no drift correction | 47 | -1.154 | -1.191 | | |

The other brackets (single Gaussian, morphological i 34.5 / 37.8, AD variants, [M/H], gas mass, D 759, gas profile at
i 48) span -0.68 to -0.88. Shape p is 1 everywhere because A_nc dominates the errors.

## Inclination: what the data permit

- **Velocity fields, centre free (frozen):** GH 47 (profile 46-49; block bootstrap 95 % 19.5-52.0, 11 of 200 draws below
  30); single Gaussian 47; release NA / robust moment-1 25 / 22; LGLBS 32 (26-33, but at PA 136). Halves disagree
  (12-54). With the A5 multi-start, the free centre wanders 160" from the optical centre.
- **Centre fixed at Oh's (A6, reported):** GH 42 (bootstrap 32.6-59.6); NA moment-1 41 (bootstrap 20.1-56.9); LGLBS
  30" moment-1 25 (profile 17-26, bootstrap 12.0-47.6), but at a kinematic PA of 153, 80 deg from the HI / optical
  major axis (71-84). The kinematic PA comes out 38-50 for LITTLE THINGS: a twisted, non-circular field.
- **3D cube (own thin-disc model, beam-convolved; pyBBarolo would not build):** at fit F's geometry (PA 50) it prefers
  20. At Oh's centre and PA (A7) the chi2 is lower by 88,000, and there the cube prefers **55** (cf. FN4a 53.5). The 3D
  inclination is therefore set by the adopted PA and centre, not by the cube.
- **Morphology:** HI 34.5 (LT) and 32.7 (LGLBS); optical 37.8; stars (Taibi) 32-36 +- 11.
- **Frozen union rule: 20-52 deg, so "can it reach 18-25" reads YES at the 20-25 end.** That reach rests on the bootstrap
  tail and on the 3D grid at a geometry the cube itself rejects. Given KA1, the honest statement is that the HI kinematics
  do not exclude 20-25 deg.
- **None of this reaches what form B needs.** With the ring curve refitted at each fixed i, Delta_gas(B) = 0 only at
  **i = 11.0 deg** (both footings), against -0.36 at 18 deg, -0.46 at 20 and -0.51 at 25. Newton crosses 0 at i 35. MOND
  never crosses inside 10-80 deg. The 3D law-constrained fits (Vrot fixed to the law minus AD) miss the cube at every
  i (best i 15, Delta chi2 11,649 / 15,149 per beam). Newton does no better in the cube (best i 30, Delta chi2 12,512).

## Other checks

- **KA2 / Oh's inclination (lead note):** Oh's VizieR curve matches my **raw** ring curve at **i 35** (offset -2.0 km/s,
  chi2/N 0.14) or my **AD-corrected** curve at **i 48** (-0.7 km/s, 0.32). Their raw curve at i 48 is 4.9 km/s below
  Oh's. So the table is either a raw curve deprojected at 35 deg or a drift-corrected curve at 48 deg; the data cannot
  tell which. If it is the first, LGJ1's i-48 rescaling sits 0.225 dex too high, but my own curves do not depend on this.
- **Stars (A2c):** gas V_c(1.4 kpc) 13.5 +- 1.7 vs Kirby-based 18.7: NOT consistent (gas lower). V_c(2.0 kpc) 15.9 +- 2.0
  vs MUSE 15 +- 2: consistent. The stars support an inclination of about 35-48 deg for the gas, not 11.
- **Mutation:** MU1 (law mock through the full pipeline): PASSES at -0.129 +- 0.074. So the pipeline is not biased
  enough to fake the fail, though it reads about 0.13 dex low. MU2 (receding half reflected): median Vrot -2.1, BITES.
  MU3 (V x 1.5): +0.3522, BITES.
- **Hand estimate:** "i 40-55, interval 30-65; 18-25 not permitted; B about -0.6 to -0.8, not FRAGILE; Newton about 0" was
  a HIT on the level and on Newton, and a MISS on the inclination power, which is much weaker than guessed (KA1).

## Files

`icg1_prep.py` (bin the cube, Gauss-Hermite / Gauss fits) -> `icg1_prep.out`; `icg1.py` (tilted rings, profiles, bootstrap,
halves, KA1) -> `icg1_2d.json`, `icg1_2d.log` (first run before A5: `icg1_2d_run1.log`); `icg1.py --mutate` ->
`icg1_MUTATE_2d.*`; `icg1_3d.py` -> `icg1_3d.json/.out`; `icg1_3d_oh.py` -> `icg1_3d_oh.*`; `icg1_fixc.py` -> `icg1_fixc.*`;
`icg1_grade.py` -> `icg1.json`, `icg1.out`; `icg1_law.py` is LGJ1's code copied verbatim (line ranges marked);
`icg1_model.py`, `icg1_tr.py` are helpers. Data: `_external_data/icg1/` (156 MB after deleting the 1.8 GB raw cube;
SHA256SUMS, SOURCES.txt). One process at a time, peak RSS about 2 GB, about 2 h of compute in all.
Limits: thin disc, constant PA and i (no warp model, although the kinematic PA differs from the morphological one); 3D
fits capped at 15 iterations; the 3D sigma is used for AD; LGLBS entered only as 30" moment maps.
