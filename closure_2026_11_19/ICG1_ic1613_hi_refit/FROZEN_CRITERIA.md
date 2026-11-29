# ICG1 frozen criteria: independent re-derivation of IC 1613's HI kinematics from the LITTLE THINGS cube, and the form B gas row

2026-11-19. Written before any ICG1 script exists, before any velocity field, tilted-ring fit or cube fit is computed,
and before any derived curve is compared with any law. The author has read LGJ1's FROZEN_CRITERIA / RESULT / AMENDMENTS
and code, FN4a's README (cube fit 2026-11-04: law fails 15-60 deg; free fit prefers 53.5 deg), AZ46's README, and Oh et
al. 2015's VizieR tables (IC 1613: centre 01 04 49.6 +02 08 14.1, Vsys -232.2, PA 73.7, i 48 FIXED with zero error,
V(Rmax 2.71 kpc) 16.9, Viso(Rmax) 21.1). The only kinematic number seen from the new downloads before freezing: the
NA moment-1 map's min / max (-370 / -100 km/s) while reading its header. Not blind. TEST lane: adopts nothing, relabels
no lane, changes no scorecard word. kappa = 1/2 FITTED; not theory closed. Cold dark energy is a gravitating field
component, never a particle. Footings canonical (a0 9.3603e-11) and alt (1.1312e-10), graded separately, never pooled.
Form B: no external field. No git actions.

## 0. Question

LGJ1 graded Oh 2015's curve (i 48 adopted, not fitted by Oh) at -0.764 / -0.800 dex below form B; the law needs i = 18.0 /
17.2 deg. ICG1 asks whether the HI data themselves (velocity field and cube) permit an inclination, a non-circular /
pressure correction or a beam-smearing correction that brings the curve to the law, and grades the re-derived curve with
LGJ1's statistic.

## 1. Data (frozen)

- Primary: LITTLE THINGS VLA natural-weighted cube IC1613_NA_ICL001.FITS (NRAO bulk server), its own CLEAN beam
  from the header (or, if absent, FN4a's recorded NA beam 13.19" x 10.99").
- Reported velocity-field brackets: the release moment-1 maps IC1613_NA_XMOM1 and IC1613_R_XMOM1.
- Moment 0 for surface density: LGJ1's NA moment-0 map (same file, on disk).
- Other public cubes (Lake & Skillman, MeerKAT / ASKAP): searched; used only as a reported bracket if a public cube is
  found and fits the 2 GB cap; not required.
- Distance primary 731.14 kpc (LGJ1), error 14 kpc (LGJ1 A4); bracket 759.

## 2. Velocity fields

- Cube spatially binned 4 x 4 (6" pixels) with channels unchanged; per-channel noise rms from line-free end channels
  (sigma-clipped). Spectra fitted where the binned peak exceeds 4 x rms (binned) and the integrated flux in the source
  mask (cube smoothed to 2x beam, > 3 rms, at least 2 adjacent channels) is positive.
- Per spectrum: (a) Gauss-Hermite h3 fit (amplitude, v0, sigma, h3, flat baseline) -> v_GH = v0 (PRIMARY);
  (b) single Gaussian (v, sigma) (bracket); (c) release moment-1 resampled to 6" (reported bracket).
  Accept: fitted v inside the cube's velocity range, 2 < sigma < 40 km/s, formal error on v < 5 km/s.
- Dispersion map from the single-Gaussian sigma (observed, beam-smeared; reported), and from the 3D fit (Section 4).

## 3. Tilted-ring fit (2D)

- Rings 20" wide from 10" to the last ring with >= 40 % azimuthal filling (using pixels outside +-20 deg of the minor
  axis). Weights |cos theta| (theta = azimuth in the disc plane from the receding major axis); pixels within 20 deg
  of the minor axis excluded.
- Model: v = Vsys + sin i [Vrot(R) cos theta + Vrad(R) sin theta]; Vrot, Vrad free per ring (linear least squares);
  global centre (x0, y0), Vsys, PA, i.
- Error model: per pixel sigma^2 = e_v^2 + sigma_nc^2, sigma_nc set so that the best global fit has chi2 / dof = 1
  (absorbs non-circular motion); then chi2 divided by pixels-per-beam (beam area / pixel area) for independence.
- chi2(i): i on a 1-deg grid 10-80 deg, all other globals re-optimised at each i (profile likelihood). 2-sigma interval
  = Delta chi2 <= 4. Also: block bootstrap (60" x 60" sky blocks resampled, 200 draws, seeded) of the best i;
  reported 2.5-97.5 %. Also halves: approaching / receding side alone, R < and > 400" alone (reported).
  "Inclination permitted at 2 sigma" = the union of the Delta chi2 interval and the bootstrap interval.
- Fits reported: (F) i FREE (best fit); (O) Oh geometry (centre, Vsys, PA, i fixed to Oh 2015); (M) i fixed to the HI
  morphological value (ellipse moments of the moment-0 map > 1e20 cm^-2-equivalent level: the 3 x rms contour of the
  map's outer isophote region, i from the axis ratio with q0 = 0.2) and to the optical eps 0.2 (i = 37.8 deg at q0 0.2).
- Harmonic decomposition (geometry of F): per ring, v - Vsys = c0 + sum_{m=1..3} (c_m cos m theta + s_m sin m theta);
  A_nc(R) = sqrt(s1^2 + c2^2 + s2^2 + c3^2 + s3^2) / sin i (deprojected); reported per ring, and used as a systematic.
- Law-constrained 2D fit (reported, not a grade): Vrot(R) fixed to the law's V_c with the asymmetric drift of Section 5
  removed (Vrot^2 = V_law^2 - AD^2, floor 0), free i, PA, centre, Vsys, Vrad per ring; Delta chi2 against fit F with the
  same error model. "The law fits the velocity field" iff Delta chi2 <= chi2_0.95(N_rings).

## 4. 3D fit (cube; beam smearing)

- pyBBarolo if it installs cleanly; else (expected) an own thin-disc cube model: 3" model grid; each model pixel emits
  a Gaussian line at v = Vsys + sin i Vrot(R) cos theta with dispersion sigma(R) (Vrot, sigma per 60"-wide ring,
  linear interpolation), surface brightness from the azimuthal moment-0 profile at the trial geometry; convolved per
  channel with the CLEAN beam (FFT); binned to the 6" data grid; "local" normalisation (each model spectrum scaled to
  the observed spectrum's integrated flux in the mask). chi2 over masked voxels with the channel rms, divided by
  pixels-per-beam and by the best free fit's chi2_red.
- Free fit at i in {15, 20, 25, 30, 35, 40, 45, 48, 50, 55, 60, 65} with centre, Vsys, PA fixed to fit F; Delta chi2 <= 4
  gives the 3D 2-sigma inclination interval (reported alongside the 2D one, union taken for "permitted").
- Law-constrained 3D fit: Vrot fixed to the law (minus AD from the 3D sigma), sigma free, same i grid. Reported.

## 5. Asymmetric drift

V_c^2 = V_rot^2 + sigma^2 (-dln Sigma / dln R - dln sigma^2 / dln R) (thin, isotropic; LGJ1's sign convention).
Sigma(R): azimuthal moment-0 profile on the 20" rings at the curve's geometry; sigma(R): ring median of the 3D fit's
sigma if the 3D fit runs, else the single-Gaussian dispersion map ring median. Both smoothed with a Gaussian of FWHM 60"
in R before the log derivative (np.gradient). Correction applied as computed (negative V_c^2 floored at 0, disclosed).
Brackets: no correction; sigma held constant (only the Sigma term); sigma from the observed (beam-smeared) map.

## 6. The graded curve and the statistic (as LGJ1)

- PRIMARY curve: 2D fit F (GH velocity field, i free at its best value), asymmetric-drift corrected (Section 5), per-ring
  error e_V = sqrt(e_stat^2 + A_nc^2 + (half the approaching-receding difference)^2), radii at the adopted distance.
- Baryons and laws: copied (not imported) from LGJ1 gas_rc: Freeman stellar disc (SFH Upsilon_V 0.657 at [M/H] -1.31,
  LVD r_h, eps 0.2) + exact razor-thin ring gas disc with M_gas = 8.107e7 Msun (731.14 kpc; 1.33 He), gas profile shape
  from the moment-0 map deprojected at the curve's own geometry. Form B g = g_N nu(g_N / a0) per footing; Newton; MOND
  a0 1.2e-10 (no cut, no external field).
- Delta_gas = log10 of the inverse-variance-weighted mean of V_obs^2 / V_pred^2 (weights 1/(2 V e)^2), error inflated by
  sqrt(N / n_eff), n_eff = R_max / beam FWHM; s = sqrt(stat^2 + (k_U 0.15)^2 + (k_D sigma_logD)^2). Shape chi2 at the
  best scale divided by the inflation^2, p_shape with n_eff - 1 dof.
- Words (form B, each footing): STILL FAILS LOW if Delta + 2s < 0; FAILS HIGH if Delta - 2s > 0; PASSES if neither and
  p_shape >= 0.001; NO VERDICT if 2s > 0.5, or p_shape < 0.001 with the level passing, or a known answer fails.
- FRAGILE if one single bracket flips the word. Brackets: i = lower and upper edge of the 2-sigma permitted interval;
  i 48 (Oh geometry fit O); morphological i (HI and optical); velocity field single Gaussian; release NA moment-1;
  release robust moment-1; 3D fit curve (at the 2D best i and at the 3D best i); AD brackets (Section 5); no A_nc
  in the error; [M/H] -1.71 / -0.71; gas mass Oh 5.93e7 (rescaled); D 759; gas profile fixed at i 48 (LGJ1's).
- Reported: Delta_gas(i) on the grid 10-80 deg using the ring curve refitted at each fixed i, and the i at which
  Delta_gas = 0 for form B can / alt; compared with the 2-sigma permitted interval. The question "can it reach 18-25
  deg" is answered YES if any part of 18-25 lies inside the permitted interval (2D or 3D union), else NO.

## 7. Known answers (must pass before any word is read)

- KA1 (2D mock): a mock velocity field on the real pixel mask and real |cos| weights, flat V 20 km/s (rising inside 300"),
  Vsys -232, PA 74, i = 48 and i = 20 (two mocks), noise = the real e_v plus a smooth random non-circular field of rms
  5 km/s (correlation 60"), seeded. Pass: the true i inside the recovered 2-sigma interval and best i within 8 deg;
  Vrot within 15 % (median over rings).
- KA2 (Oh reproduction): fit O (Oh geometry) reproduces Oh 2015's rotdmbar IC 1613 curve: on Oh's radii (my curve
  interpolated, 0.25-2.7 kpc at 0.7 Mpc), weighted mean offset |mine - Oh| <= 3 km/s and chi2 / N <= 3 (errors in
  quadrature). Pass if EITHER my raw ring curve or my AD-corrected curve passes (Oh's table type is ambiguous: its last
  point equals Oh's V(Rmax) 16.9 while Oh lists Viso(Rmax) 21.1); which one passes is reported.
- KA3 (3D mock, run only if Section 4 runs): a mock cube from the model at i 30 with known V and sigma plus noise at the
  channel rms; the 3D free fit's best i within 7.5 deg of 30 and Vrot within 15 %. If KA3 fails, the 3D numbers are
  reported but not used in "permitted" or in brackets.
- KA4 (law code copy): the copied LGJ1 machinery on Oh's curve reproduces LGJ1's Delta_gas -0.764 / -0.800 (B can / alt)
  to 2e-3.

## 8. Mutation (`--mutate`, separate outputs)

- MU1: the observed velocity field replaced by a law mock (form B canonical V_c minus AD, observed at i 48 with the real
  mask and the KA1 noise): the primary pipeline must read PASSES (|Delta| < 2s) for form B canonical. Bites if it does not
  (then the pipeline is biased low).
- MU2: velocities on the receding half reflected (v - Vsys -> -(v - Vsys)): the fit F must lose rotation (median Vrot <
  5 km/s or chi2 at least doubled).
- MU3: final V_obs x 1.5: Delta_gas rises by 0.352 to 1e-3.

## 9. Hand estimate (frozen, before computing)

The velocity field constrains i weakly (slow rotator, holes): best i 40-55 deg, 2-sigma interval roughly 30-65 deg; 18-25
not permitted (NO), but the low edge may come within 10 deg. The re-derived curve at the best i: rotation 15-22 km/s at
2-2.7 kpc; form B STILL FAILS LOW at about -0.6 to -0.8 on both footings, not FRAGILE unless the low-i edge goes below 25;
Newton near 0 (PASSES); MOND as form B. The 3D fit raises the inner curve (beam smearing) by a few km/s; the outer
level barely moves.
