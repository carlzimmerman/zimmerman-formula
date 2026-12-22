# GAX1 FROZEN CRITERIA: why do the giants run too fast beyond 30 degrees, and how fast do they really thin out?

2026-12-21. Committed before any speed, density or scale length of giants placed by Gaia DR4's own parallaxes. Information only; no gate word moves; adopts nothing. kappa = 1/2, 5.41 and
L* FITTED. Footings canonical / alt never pooled. Rule 6 stays ADOPTED. NCM1's and GDL1's frozen words stay as they are.

## 0. Known before this file (not blind)
- NCM1 (origin ff9515e5e0): at 12-18 kpc giants run +14.8 (canonical) / +8.2 (alt) km/s above form B within 30 degrees of azimuth and +28.8 / +22.2 beyond; Cepheids show no such jump. Its word
  "a kick could hide it" needs the giants to thin out over about 1.05 kpc.
- GDL1: 1/h = 0.670 +- 0.177 per kpc (h 1.49 kpc); its two brightness halves gave 1.18 and 1.64, unexplained. MWD1 D7 and ODS1: beyond 13 kpc the giants' distances run 4 to 23 % longer than Gaia's.
- All those lanes place the giants with spectral parallaxes (Zhang et al. 2023). Seen today for the same speeds, split by direction: beyond 30 degrees the forward scatter left after noise removal
  grows from 21 to 33 km/s, the outward scatter from 28 to 34-38, the mean forward speed from 213 to 224.
- Seen today, distances only (`gax1_calib.py`): against DR4 the spectral parallaxes scatter 1.9 times more than claimed (0.023 mas against 0.012) and are offset by brightness, from +32 % at M_RP -2.75 to
  -8 % at 0. With these two facts and nothing else a simulation gives back the 9 to 14 microarcsec mean offset of the outer giants.
- Seen today, simulated giants only (`gax1_core.py`): a disc with NO dependence on azimuth, read through the spectral errors, shows +2 within 30 degrees and +23 beyond; read through DR4's errors +1 and +13.
- Published, read today: after the correction `tentative_parallax_bias` DR4 parallaxes are off by +3.9 (red clump), +1.8 (RR Lyrae), +2.2 (Cepheids) microarcsec, and about 13 lower at the red end
  (arXiv:2612.30241); DR4 errors can be 10 % too small for good stars (arXiv:2612.02792). Giants here are red. Prior on the zero point: 0 +- 10 microarcsec.
- NOT seen: any speed, density or scale length with DR4 distances.

## 1. Data
MWD1's giants and cuts unchanged (Zhang quality < 8, DR4 logg 0-2.2, BP-RP >= 1, [Fe/H] >= -0.6, |v_z| < 100 km/s, |z| < 1 kpc or |z|/R < tan 6 degrees), except that distance = 1 / (DR4 parallax -
`tentative_parallax_bias`), its error is DR4 `parallax_error`, and the cut S/N >= 5 is on it. Frame, noise removal (50 draws), cells (rings 8, 9, 10, 12 to 17 kpc x 10 degrees, >= 100 stars) and formula are NCM1's.
Cepheids unchanged.

## 2. The simulated correction
- `gax1_core.py`: stars drawn from a disc with outer scale length h (T2's result), inner 3 kpc, break at 12 kpc; observed luminosity function, dust and completeness; DR4 errors of real stars of the same magnitude
  and direction; speeds from the same force balance with form B canonical + 13 km/s. Eight runs averaged.
- Correction per cell = simulated reading minus simulated truth, for V_c and for the mean outward speed u. It is subtracted from the real cell.
- **Kept cells:** abs(correction) <= 10 km/s in both.
- Derivatives with respect to the zero point (+-5 microarcsec), the error scale (x 1.1) and 1/h (+-0.1) come from the same runs with the same random numbers.

## 3. Tests and words
**T1 the cause.**
- T1a, old distances. Giant cells of NCM1 at 12-18 kpc: E = one constant per ring + a_E x (simulated spectral-error pattern); u likewise with a_u. The pattern has no free number (offsets and scatter from
  `gax1_calib.json`). MATCHES if a_E and a_u both lie in 0.5 to 1.5 and are >= 3 sigma from 0 (weights 1/(variance + 3^2), errors scaled to chi2 per degree of freedom >= 1). Else NO MATCH.
- T1b, Gaia distances. Kept cells at 12-18 kpc, corrected: one constant per ring plus zero point z, fitted to E and u together with the prior; z_E and z_u also separately without it. Jump J = mean over
  rings of (E beyond 30 degrees minus E within), after removing the fitted z; its error from a ten-sector jackknife. JUMP GONE if abs(J) < 5 km/s and abs(J) < 2 sigma. JUMP STAYS if J >= 5 and >= 2 sigma. Else UNCLEAR.
- Word: DISTANCE ERRORS ARE THE CAUSE (MATCHES and JUMP GONE); PART OF THE CAUSE (one of them); NOT THE CAUSE (neither).

**T2 the thinning rate.** GDL1's code unedited with DR4 parallaxes (`gax1_density.py`), outer zone 12-18 kpc, within 30 degrees, M_RP -2.5 to -1.5. Statistical error by jackknife; systematic = largest single shift among: the
two brightness halves; limit RP 14.0; no quality cut; logg <= 2.2; zero point +-10 microarcsec; k 1.4 and 1.8; S/N >= 8; azimuth 20; errors x 1.1; single exponential; RUWE < 1.4.
- Word: MEASURED if the total error is <= 0.10 per kpc and the two brightness halves differ by < 0.10 or < 2 sigma; else STILL UNCERTAIN.
- NCM1's loophole value 1/h = 0.95: EXCLUDED if it lies >= 2 sigma above the result; ALLOWED if <= 1 sigma above (or below the result); else STRAINED.

**T3 the repaired giants.** NCM1's fit without a kick, giants only: offset beyond 12 kpc +- error, for all kept cells and for those within 30 degrees. Word per footing: STILL ABOVE if >= 2 sigma, else NOT ABOVE.

**T4 the kick test again.** NCM1's T4 unedited (ages 10 to 1000 Myr, ten-sector jackknife, its stored D), with giant cells corrected and kept as above. Knobs: Sun forward 5, Sun inward 2 km/s; Cepheid distances 7 %; zero point 10 microarcsec;
DR4 error scale 10 %; giants' 1/h outside with T2's total error and inside 0.096 (each including its effect on the correction); baryon scale 0.06.
- Word per footing as in NCM1: NO KICK FOUND, ONLY A FRESH KICK, or A KICK COULD HIDE IT.

**Lane word per footing:** LOOPHOLE CLOSED if T4 gives NO KICK FOUND or ONLY A FRESH KICK; LOOPHOLE OPEN otherwise. A shorter h or a larger repaired excess counts against form B canonical in the outer Milky Way,
a smaller excess counts for it. Both are reported the same way.

Information without words: S/N >= 8; spectral logg instead of DR4's; RUWE < 1.4; no correction; giants within 30 degrees only; Cepheids only; 1/h from star counts of the kinematic sample itself.

## 4. Checks
- KA1: with the spectral parallaxes the code returns NCM1's stored giant cells (E and u) to 0.02 km/s.
- KA2: a new simulation treated as real (h 1.2, excess 8 km/s, zero point +10 microarcsec), corrected with separate runs: excess back within 1.5 km/s, zero point within 3 microarcsec from E and from u.
- KA3: density mocks return h 1.0, 1.4, 2.7 within 10 % (run before this file; passes: 1.01, 1.41, 2.68).
- KA4: simulated stars without distance errors return the planted excess within 0.5 km/s in rings 13 to 17.
- M1: without the correction J must grow by >= 5 km/s. M2, power: +10 km/s of forward speed planted on the real stars beyond 30 degrees must raise J by >= 5 km/s, else T1b's word is information only.
  M3: with the simulated u pattern mirrored in azimuth a_u must turn negative.
- Lean: the word rules on the read values; a false twin must fail.
