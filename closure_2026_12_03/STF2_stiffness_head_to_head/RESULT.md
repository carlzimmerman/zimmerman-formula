# STF2 RESULT: form B's two stiffness points, head to head

2026-12-03. On the owner's "test both". Rule 6 in force at both points; both footings; never pooled.

- Criteria `FROZEN_CRITERIA.md` were committed alone first (c2a5ba3a6c).
- Amendment A1 (54d79f319f, the owner's "i would like our theory to follow the data") makes the lane end with a
  recommendation. It was written after the first run's words had been seen.
- Final run: `stf2_grade.py` -> `stf2_grade.out` / `.json`. Second path: `stf2_check.py` -> `run_check.log` /
  `stf2_check.out`. Twins as listed below.
- kappa = 1/2 and 5.41 FITTED. Rule 6 stays ADOPTED. Cold dark energy is never a particle. **Adopts nothing.**

**P0** is the adopted v3s mu_K < 0.1 per Mpc, graded at 0.1, the edge kindest to P0 (0.05 is printed beside it and
fails the same rows). **P9** is mu_K = 1e9 per Mpc.

## Recommendation (Amendment A1)

**Both footings, the same: P9.** P9 passes 7 of the 8 data rows that separate the two points. P0 passes none of them.
The rows the two points share carry the same words at both. The footings agree, so the lane recommends P9. Adopting it
is the owner's dated decision, recorded as chosen after the data.

## The table (canonical; alt is the same word for word, with numbers within 0.2 %)

| row | kind | P0 (mu_K 0.1) | P9 (mu_K 1e9) | source |
|---|---|---|---|---|
| S1 BBN stiff phase (0.1 MeV) | data | **FAILS**: 5.3e14 against 0.067 | PASSES: 5.3e-6 | STF1 code, recomputed |
| S3 forest, c_s at z 2 <= 13 km/s | data | **FAILS**: 2,213 km/s | PASSES: 2.2e-7 km/s | recomputed |
| S5 CMB-lensing Jeans line (mu_K >= 631) | data | **FAILS** (GL1 dchi^2 667.5) | PASSES | GL1 |
| C1 DESI DR2 BAO, 13 numbers | data | **FAILS**: r_d 1.98 Mpc, 0.0132 of P9's from the same code, so every distance off by a factor of about 76 | PASSES, carried from CSA1 (form B 10.65 / 13); see D1 | recomputed / CSA1 |
| C2 DESI DR1 f sigma8 (every pull <= 2) | data | **FAILS**: f sigma8 at 0.10 of P9's; pulls -3.5, -7.6, -7.9, -8.2 | PASSES: pulls +1.13, -0.49, -0.20, +0.62 (CO2) | recomputed (growth ODE) |
| C3 PR4 CMB-lensing amplitude (within 2 sigma) | data | **FAILS**: prediction 0.348 of P9's; data / prediction 2.86 +- 0.07 | PASSES: 0.993 +- 0.024 (CO2) | recomputed (Limber) |
| C4 S8 against raw KiDS (within 3 widths) | data | **FAILS**: sigma8 0.138, 36.9 widths below 0.736 | **FAILS**: 0.827, 5.6 widths above (CO2: EXCLUDED AT 3 SIGMA as frozen, TENSION post hoc) | recomputed / CO2 |
| C6 forest at flux level | data | **FAILS** through S3 | PASSES: HOLDS AT FLUX LEVEL, fragile (XJ1 A5, k = 3) | S3 / XJ1 |
| S2 cold at z 3400 | premise | FAILS | PASSES | recomputed |
| S4 primary CMB treats the share as dust | by construction | FAILS: stiff energy 3.5e3 x radiation at z 1090 | PASSES | recomputed |
| S6 growth in the dust limit | theory line | FAILS | PASSES | recomputed |
| S7 caustics form (rule 6's R_3 exists) | theory | **NOT DECIDED**: X14's reading passes; the polytrope reading fails (c_s at the fold 1e4-1.5e5 km/s, Jeans-stable) | PASSES under both readings | recomputed |
| C7 L189Z1 high-z rotators | prediction | Delta 0.00 dex (no input takes mu_K), carrying S7's caveat | Delta 0.00 dex | L189Z1 |
| C5 clusters, Press-Schechter n(> 1e14.5) ratio | information | 4e-39 of P9's | 1 | recomputed, not graded |
| KZD1, LFL1 (G12), OCR1 H1, G15 | data (Gaia DR4) | NO VERDICT / PASSES (LEVEL) / LEVEL (FRAGILE) / NOT DECIDED, all with S7's caveat | the same words | carried; inside the Milky Way's R_3, so the stiffness cannot enter |
| ARA3 G0-G15 and the PAPER72 v1.8 / rule-6 scorecard | mixed | as recorded | as recorded | carried (STF1). The fails the two points share: G0, G2, G8, G10, G11, G13, rows 20, 25 and 36, and the alt matter-level forest |

**Rows where P0 and P9 differ:** S1, S3, S5, C1, C2, C3, C6 (data), and S2, S4, S6, S7 (premise or theory). Only C4
fails at both, and in opposite directions: P0's clustering is far too weak, P9's a little too strong.

**Tally (A1, per footing).** On the separating data rows, P9 has 7 PASSES and 1 FAILS (C4); P0 has 0 PASSES and 8 FAILS.
Rule 1 decides it, so no tie-break is needed. Canonical recommends P9, and so does alt.

## What it says in plain words

The adopted point P0 is not a cold component.
- In the early universe it is a stiff fluid that dominates everything. It wrecks BBN, the CMB and the BAO ruler (a
  sound horizon of 2 Mpc in place of 150).
- Later its pressure holds it smooth below about 100 Mpc. Clustering collapses: sigma8 0.14, f sigma8 a tenth of
  what DESI measures, CMB lensing a third.
- These numbers are generous to P0. The growth code starts it as dust at z = 10, which is not what it was.
- Under the polytrope reading of the record, P0's cold part cannot even fold, so rule 6's third caustic is not
  defined at P0.

P9 is the dust limit that the CMB fit, the growth row, the lensing rows and the rule-6 construction already assumed.
It passes all of them, and it keeps every fail the record already lists. **It fixes the stiffness and nothing else.**
The cost is the one STF1 found: rule 6 alone keeps the cold part out of galaxies and the Solar System, and rule 6 is
not derived.

## Checks

- **K1.**
  - The sigma8 normalisation round-trips (0.82710).
  - The P9 growth ratio is 1 to 1e-6.
  - **The absolute BAO check FAILED.** At P9 the simplified code gives chi^2 38.9 (z_d 1020.7, Eisenstein-Hu) and
    33.8 (z_d 1059.94), against CSA1's 10.65. The code has no massive neutrino and a fitted drag redshift; r_d comes
    out 150.5 / 146.9 against the record's about 147.5. See D1.
- **K2, second path** (separate code: hand-written RK4 in ln a, its own quadrature and Limber): **PASS**, 0 mismatches
  over every recomputed number and point on both footings. This covers the r_d ratio, the BAO chi^2, the sigma8
  ratio, the f sigma8 ratios, A_ratio and the PS ratios.
- **Twins:** T1 (P9's growth run at mu_K 1e-3), T2 (stiff term dropped from H(z) at P0) and T3 (A_ratio planted x2
  into the checker). All three bite (`TWINS.md`): T1 gives a sigma8 ratio of 0.146; T2 brings the P0 BAO chi^2 from 7.8e8 down to 38.9; T3 reports 6 mismatches.

## Departures (all after the first run's words were seen; none can move a word)

- **D1.** K1's absolute BAO check failed. So P9's BAO word is carried from CSA1 (form B chi^2 10.65 / 13). P9 meets
  the dust premise CSA1 used: w at z 1090 is about 1e-17. P0's BAO word is read through r_d / r_d(P9) from the same
  code, 0.0132. A 1 % calibration error cannot touch a factor of 76.
- **D2.** The k grid went from 160 to 400 points in both paths. P0's growth ratio oscillates in k, and the coarser
  grids made the two paths disagree by 3-5 % on sigma8.
- **D3.** f sigma8 is now CO2's own central difference (dz +-0.005). It replaces a degree-4 fit that could not follow
  P0's oscillating sigma8(z). At mu_K 0.1 P0's pulls moved by at most 0.02; every one is beyond -3.4.
- **D4.** The Press-Schechter normalisation squared the sigma8 factor. Ratios and words were unaffected; C5 is
  information only.
- **Amendment A1's timing:** stated in the amendment itself.

## Limits

- No Boltzmann run and no N-body run. C2-C4 use a two-fluid linear ODE on an Eisenstein-Hu no-wiggle shape, with P0
  started as dust at z = 10. C4 uses a simplified stand-in (3 KiDS widths) for CO2's chi^2 rule.
- S7's two readings are the record's own. Which one is right for v3s's K(Q) sector is not settled here.
- No Lean certificate. Nothing is deposited.

**For the owner (one yes / no question):** under your rule that the theory follows the data, STF2 recommends P9. Do you
adopt mu_K = 1e9 per Mpc as form B's stiffness, dated today and recorded as chosen after the data?

Adopts nothing. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED.
