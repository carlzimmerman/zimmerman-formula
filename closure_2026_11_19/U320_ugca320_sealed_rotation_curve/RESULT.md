# U320 RESULT: UGCA 320 (DDO 161), sealed law curve graded on the MeerKAT + MUSE curve

2026-11-19. TEST lane. Adopts nothing. Relabels no row. kappa = 1/2 FITTED; not theory closed.

## Words (frozen rule, `u320_grade.out`)

| | outer mean V_obs / V_pred (R 5 to 11.4 kpc, 25 points) | ln Q | sigma | z | word |
|---|---|---|---|---|---|
| canonical | 59.8 / 71.1 km/s | -0.173 | 0.072 | -2.41 | **NO VERDICT FRAGILE** (gas scaled to 1.36 x M_HI: PASSES, z -1.98) |
| alt | 59.8 / 74.2 km/s | -0.216 | 0.072 | -3.003 | **STILL FAILS LOW FRAGILE** (8 of 14 variants give NO VERDICT: i -4 deg, Upsilon 0.2, e_act 0.05, D -1 sigma, h 0.5, gas tail, gas scaled to M_HI, RCF1 kernel) |
| Newton twin | 59.8 / 30.7 km/s | +0.666 | | +7.82 | STILL FAILS HIGH |

The law overpredicts on both footings: 16 per cent (canonical) and 19 per cent (alt) high in the outer window. The alt
fail sits 0.003 in z past the line. Newton misses by a factor of 1.95 on the other side, so the row has power (about
12 sigma between the two).

## Shape (per point; reported, not the word)

- The residual ln(V_obs / V_law) runs from about -0.8 at 0.5 to 1 kpc, through -0.55 at 2 kpc and -0.38 at 4 kpc, to
  -0.13 at 8 to 9.9 kpc. The last point (11.4 kpc, low-resolution cube) drops back to -0.24. Slope in the window
  +0.018 per kpc. Of the 28 points inside 5 kpc, 19 sit below -3 sigma on the canonical footing.
- Inside about 2.5 kpc the observed curve lies on the baryons alone (Newton 24.5 vs observed 27.2 km/s at 2 kpc;
  14.0 vs 13.6 at 1 kpc). The law adds a factor of about 2 there. The paper reports a central outflow, double-peaked
  spectra and a non-circular component (removed before fitting), and the disc is near edge-on (74 deg), so the inner
  points carry more modelling than the outer ones. But this is a slowly rising curve that the law, with no free
  parameter, does not follow.

## Red team (post-seal, reported; `check_baryon_curves.out`)

- The paper's own gas curve (ROTMOD, sech^2 0.1 kpc, 1.36) is 15 to 17 per cent lower in V than this lane's gas from the
  same figure's profile: 26.2 against 30.4 km/s at 8 kpc. The profile integrates to 1.138 x (1.36 x M_HI) (KA5,
  disclosed at the seal). The stellar curves agree to within 5 per cent.
- With the paper's own baryon curves, the law gives an outer mean of 66.5 (canonical) and 69.5 (alt) km/s, so z = -1.6
  and -2.3 on the same sigma. The outer level is therefore within reach of a gas-normalisation choice. The inner deficit
  does not move: the residual stays at -0.76 / -0.54 / -0.43 / -0.34 at 1 / 2 / 3 / 4 kpc.
- SPARC DDO 161 (VLA, Cote+2000; already in the record's sample; reported only): canonical PASSES FRAGILE (z -1.95),
  alt NO VERDICT FRAGILE (z -2.73); inner residuals -0.2 to -0.3 at 2 to 4 kpc. The SPARC curve sits 4 to 6 km/s
  above the MeerKAT curve in the outer window.

## Environment

This is not the Antennae / NGC 4038 group, which lies at about 22 Mpc. UGCA 320 is the main galaxy of an isolated
dwarf group with UGCA 319, which is at 5.75 Mpc (TRGB) and shows signs of tidal interaction. The nearest larger galaxy
is NGC 5068 at 5.16 Mpc. The provisional SI estimate of the actual external field is about 0.004 (NGC 5068) to 0.018
(UGCA 319) a0, inside the frozen 0 to 0.05 bracket. In the actual-field reading it moves V by less than 0.1 per cent,
so the external field cannot account for the overprediction.

## Data read (caveat)

The observed curve is NOT tabulated. It was read from Fig. 9a's **vector paths**: marker centres and error-bar
endpoints, with no pixel reading (`extract_rotation_curve.py`). The axis calibration residual is 0.0004 pt (about
1e-4 km/s). Panels a and b agree to 1.5e-5 km/s. Marker and error-bar centres differ by at most 0.30 km/s. A 0.5 km/s
read floor was added per point. The read error is negligible; what is left is the paper's own plotting precision and
its modelling (asymmetric drift, non-circular component, geometry). The gas profile was read the same way. 53 points:
7 H-alpha, 40 r00_t00, 4 r05_t60 and 2 r10_t90. No reduction of the public MeerKAT cube was attempted.

## Files

- Sealed (before Fig. 9 was opened; hashes in SEAL.md, re-verified OK after grading): PREDICTION.md, u320.py,
  u320_grade.py, prediction_table.csv, u320.out, u320_mut.out, u320_results.json, extract_gas_profile.py,
  inputs/sigma_gas_fig.csv.
- Stage 2 (SHA-256): observed_curve.csv 9272959f748e307b6e40fe4779bbac39e79e6b84338470a20b94cab9171b554f;
  extract_rotation_curve.py 2c6fa3085099e2ce4cd3a335ca1e41880d6355f9d0e15881de481e23d1c9b1f5;
  u320_grade.out 6a7b7b0c49b1820732ee5ef1b5ecfe5f183ffcb95f9438e118dce41671d77c7e;
  u320_grade.json 6d856e965275a6c2d416c8007dcfb9ad82b2b482dd807d178ec47c4b4f2fe234;
  check_baryon_curves.py 344a6009de1c812ce1514c4901ecf3380de7df694b4c1647679a9a70b90c909e;
  check_baryon_curves.out 9ab618c9e3c46525b0e4b39b051c22b84db1ca456131a618bd9564e95114f6ab;
  Fig. 9 PDF e3fb4a75470609aa1b7d6ec54856700d892de9a74a4167746d64cc32705a438d.
  `python3 u320_grade.py ../../real_research/data/sparc_data/DDO161_rotmod.dat` reproduces the grade byte for byte.
- Known issue: one variant gives a NaN at R = 0.09 kpc (negative central g_N from the flat-topped gas profile). It is
  inside 5 kpc and outside the window, so it does not touch the word.

Adopts nothing. kappa = 1/2 FITTED; not theory closed.
