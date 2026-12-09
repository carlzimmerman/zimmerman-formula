# RAW_CUBE — RESULT: AGC 114905 from the raw VLA cube

**FROZEN WORD: CONFIRMS THE CENTRAL TILT. G10c stays FAILS / FAILS.** Flux reference per Carl's
decision 2026-12-09 (ALFALFA 0.96, `CARLS_DECISION_2026-12-09_D7.md`).

**2026-12-09. Adopts nothing, changes no gate word, pools no footing. kappa = 1/2 and 5.41 FITTED.**
Supersedes the headline numbers of b3717dac20 (DEPARTURES D10); the reading is the same.

## Data

VLA 17A-210 (public), pipeline-calibrated MSes from the NRAO archive; every MS table file SHA1-checked
against the stage's SHA1SUMS (119 / 119 per EB). Of the five EBs, EB2244 (D) is 100 % target-flagged
by NRAO's own pipeline and is not used; EB2245 (D, 13.6 % unflagged), EB18584, EB18585, EB18586 (C) are
combined (D8). Continuum subtracted on line-free windows (D1), natural weighting, multiscale clean,
86 x 15.6 kHz channels, BARY. Beam 19.2 x 16.0 arcsec, rms 0.56 mJy/beam. CASA 6.8.0-3 (D3).
Product: `work/agc114905_CD.cube.fits`; measurement `raw_cube_measure_agc114905_CD.{out,json}`.

## Frozen S1-S3 (raw_cube_measure.py, written to the frozen text; DEPARTURES D5-D6)

| | C2 (18585 + 18586) | **CD (4 EBs)** |
|---|---|---|
| flux (Jy km/s) | 0.961 | **0.933** (ALFALFA 0.96: ratio 0.97) |
| S1 q at 1e20 / 2e20 cm^-2 | 0.899 / 0.833 | **0.906 / 0.878** |
| S1 beam-corrected i | 29 +- 9 deg | **25 +- 4 deg** |
| S2 Vproj(9.9 kpc) | 10.7 +- 1.4 | **10.0 +- 1.5 km/s** |
| V = Vproj / sin i | 22.1 | **23.7 km/s** |
| PV edge at 9.9 kpc (projected, upper bound) | 21.8 | 18.5 km/s |

## The G10c row (R = 9.9 kpc, V_b = 21.4 km/s, RAW10's FOOTS)

| footing | **central** (i 25, V 23.7) | favourable face (i 21) | unfavourable (i 29) | at i = 31 | at 33.8 | PV upper bound at i 21 / 25 |
|---|---|---|---|---|---|---|
| canonical | **-0.837** | -0.575 | -1.094 | -1.009 | -1.076 | -0.162 / -0.305 |
| alt | **-0.876** | -0.614 | -1.133 | -1.048 | -1.114 | -0.200 / -0.344 |

Reaching -0.10 needs V = 55.3 / 57.9 km/s at 9.9 kpc (canonical / alt), 2.3-2.4x the measured curve.
No face reaches the line, and neither does the PV terminal-velocity upper bound (which includes
dispersion and the beam) at the favourable tilt.

## Word

- **On the decision rule:** Delta_central < -0.10 on both footings at the measured i
  -> **CONFIRMS THE CENTRAL TILT; G10c stays FAILS.** The measured tilt (25 +- 4) is somewhat more
  face-on than the literature 31 +- 2, and that helps the row (V = Vproj / sin i rises: -0.84 here
  vs -1.01 at 31), but even the -1 sigma end (i 21) gives -0.58 / -0.61. There is no face-on escape
  at a measured inclination; the RAW10 escape needed i ~ 10 deg with W50 held fixed.
- **Flux check:** by Carl's decision (D7) the reference is ALFALFA's single-dish 0.96 Jy km/s
  (the frozen "0.73 +- 0.07" had no source in the record); the cube's 0.933 is 0.97 x that,
  inside the frozen 20 %: PASS. The word above therefore stands as the frozen word.
- Caveats: 19 arcsec beam (26 arcsec = 9.9 kpc, so ~1.4 beams); the kinematic inclination is not
  constrained at this resolution (frozen cross-check not possible; reported, not forced); D data
  nearly all flagged by NRAO's pipeline (a re-calibration from the raw SDM would be a new lane).
