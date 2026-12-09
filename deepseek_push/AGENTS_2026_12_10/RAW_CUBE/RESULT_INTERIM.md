# RAW_CUBE — INTERIM RESULT (C configuration only: EB18585 + EB18586; 2 of 5 EBs)

Not the frozen word. The frozen measurement is on the combined C+D cube; EB2244, EB2245
(D) and EB18584 (C) must be re-fetched (DEPARTURES D2). kappa = 1/2 and 5.41 FITTED.
Footings canonical / alt, never pooled. Adopts nothing; no gate word changes.

Data: VLA 17A-210 pipeline-calibrated MS, EB18585 and EB18586, every table file SHA1-checked
against the stage's SHA1SUMS (119 / 119 each; the 51 unmatched entries are weblog pages),
SHA-256 in `checksums.sha256`. Reduction `raw_cube_reduce.py` (CASA 6.8.0-3), measurement
`raw_cube_measure.py`; output `raw_cube_measure_agc114905_C2.{out,json}`.

| quantity | value |
|---|---|
| beam | 19.1 x 15.5 arcsec (natural), rms 0.65 mJy/beam per 15.6 kHz |
| line | 5406-5461 km/s (opt), vsys 5433.9 |
| integrated flux | 0.961 Jy km/s (mask); growth curve 0.90-0.95. ALFALFA 0.96. Frozen "0.73" check: FAIL (D7) |
| S1 inclination | q = 0.899 / 0.833 at 1e20 / 2e20 cm^-2; beam-corrected i = 29 +- 9 deg |
| S2 V(9.9 kpc) | Vproj 10.7 +- 1.4 km/s; V = 22.1 at i = 29 (20.8 at 31) |
| PV edge at 9.9 kpc | 21.8 km/s projected (includes dispersion and beam: an upper bound) |

| footing | central (i 29, V 22.1) | favourable face | unfavourable | at i = 31 | PV upper bound, i 29 / 31 |
|---|---|---|---|---|---|
| canonical | -0.896 | -0.484 | -1.229 | -0.949 | -0.279 / -0.332 |
| alt | -0.935 | -0.523 | -1.268 | -0.988 | -0.318 / -0.371 |

Reading: the resolved HI gives a tilt consistent with the literature 31 deg (no face-on escape;
the 1-sigma interval 20-38 deg includes 31), and a rotation speed consistent with RAW10's 26.9 km/s
at 31 deg within the errors. No face, and not even the PV terminal-velocity upper bound, reaches
-0.10. On 2 of 5 EBs this points to CONFIRMS THE CENTRAL TILT (G10c stays FAILS); the frozen word
waits for the C+D cube and for Carl's ruling on the flux reference (D7).
