# RAW_CUBE — DEPARTURES (implementation only; no frozen line, footing or decision rule moved)

D1 (2026-12-09, reduction). The first reduction fitted the continuum on channels 0:446~606,
which are the LINE channels (HI at ~1395.12 MHz TOPO = channel ~495-515 of 1024). uvcontsub
removed the HI; that cube read -0.042 Jy km/s and vsys 5328 (radio). It is VOID
(`VOID_first_run_measure.out`, kept as a record; its i = 62 deg and Delta = -2.90 are artefacts).
Fix: fitspec in frequency on line-free windows, 1391.5-1394.5 and 1395.8-1398.8 MHz (the
excluded 1394.5-1395.8 MHz is about +-140 km/s around the line; Doppler setting differs per EB,
Ch0 1391.100 MHz for the D EBs, 1391.255 for the C EBs, so channel ranges are not portable).
After continuum subtraction only 1394.2-1396.1 MHz is kept (disk).

D2 (reduction). The raw MSes of EB2244, EB2245 and EB18584 were deleted after the first (void)
split, before this fix. Their staging areas at dl-dsoc.nrao.edu were still live on 2026-12-09
(2244: 119 files 7.59 GB; 2245: 119 files 8.20 GB; 18584: ~15 GB). Re-fetch pending Carl's go.

D3 (environment). The lane's `casa/` env (CASA 6.7.2.42) no longer imports (casacore symbol
mismatch); `casa68/` (CASA 6.8.0-3, conda-forge, inside the lane folder) is used.

D4 (imaging). Cube in frequency, BARY frame, 1394.45 MHz + 86 x 15.625 kHz (v_opt ~5290-5580),
natural weighting, multiscale clean to 1.5 mJy (~2.3 sigma), per-plane beams; beam.json takes the
middle plane's beam.

D5 (measurement script). The script committed in 4dd31fd117 had bugs that the frozen text does
not allow: integrated flux summed unmasked noise over the whole cube; the HI ellipses used
2e20 and 4e20 cm^-2 (frozen: 1e20 and 2e20); the ring selection used a 1-D array
(`mask.any(axis=0)` on a 2-D mask), which put "rings" at 77-91 kpc; ring centre was the mom0
peak, not the ellipse centre; the row ignored the inclination (Delta "at 31" equalled Delta at
the measured i). Rewritten to the frozen S1-S3 text: 2-sigma mask on the beam-smoothed cube
(>= 2 adjacent channels, region at the phase centre), ellipses at 1e20 and 2e20, rings of width
= beam FWHM with centre and PA from S1, V = Vproj / sin i re-done at each tilt, ring error =
max(fit error x beam-correlation factor, ring-to-ring scatter), PV terminal velocity at
R = 9.9 kpc from the cube spectra on the major axis (line channels only).

D6 (velocity scale). Channel velocity offsets are put in the galaxy rest frame,
dv_rest = dv_opt / (1 + z), z = vsys / c = 0.0181 (a 1.8 % effect on V, ~0.016 dex on Delta).

D7 (flux check — RESOLVED by Carl's decision 2026-12-09, `CARLS_DECISION_2026-12-09_D7.md`: reference = ALFALFA 0.96, tolerance 20 % unchanged; the check PASSES). The frozen check compares with a
"published 0.73 +- 0.07 Jy km/s" that has no source in the record. The record's own value for
AGC 114905 is the ALFALFA single-dish flux 0.96 Jy km/s (Leisman 2017; RAW10 re-read 0.942,
`closure_2026_12_09/RAW10_g10c_raw_hi/raw10.out` line 53). Our cube gives 0.961 (mask) and a
curve of growth flat at 0.90-0.95 by 50-60 arcsec. Against 0.73 the frozen check FAILS (+32 %);
against the single-dish total it agrees to 0.1 %. The frozen word is not changed here.

D8 (data, 2026-12-09 evening). NRAO's own pipeline weblogs (stage 15, hifv_applycals) give the
target-field flag fraction per EB: EB2244 (D) 100.0 % flagged (calibration failed; QA score 0),
EB2245 (D) 80.7 %, EB18585 (C) 13.2 %. EB2244 is therefore NOT re-fetched; EB2245 and EB18584
were re-fetched (SHA1 119 / 119 each) and split. Unflagged fraction in the line MSes: 2245 0.136,
18584 0.624, 18585 0.955, 18586 0.902. The "C+D" cube is therefore C-dominated; D adds little.

D9 (disk). After their line MSes were written and SHA1-verified, the raw MSes of all four EBs were
removed (re-fetchable from the NRAO stage while it lives; the request ids are in provenance.json).

D10 (erratum to b3717dac20 / d3fec0ecdb). Those commits headline V = 12.4 km/s at 9.8 kpc and
Delta -1.397 / -1.436 from `raw_cube_rotcurve.py`. That script's line window (channels 27-49) is
asymmetric about the line (emission spans channels 34-51 in this cube) and clips the low-velocity
wing, which lowers the velocity-field amplitude; its V disagrees with the global profile
(W50 / 2 ~ 14.6 km/s projected), the PV edge and MP2022 (V ~ 23 at i = 32). The frozen-text
measurement (`raw_cube_measure.py`) gives V(9.9 kpc) = 22.1 (C2) and 23.7 (CD). The reading
(central tilt confirmed, G10c FAILS) is unchanged; the number is not. The same number is quoted in
FINAL_THEORY_2026_12_09.md and CLOSURE_AND_EXPLANATIONS_2026_12_09.md (not edited by this lane).
