# FMX1 departures

Criteria: FROZEN_CRITERIA.md (local f99538c93b, origin 0d215a3f19; committed alone before any FMX1 code or number).

- **D1 (with the code, before any mock or control number):**
  (a) *Mock truth.* RHC1's `mock.py` plants the law with the gravity of an UNTRUNCATED exponential gas disc of mass
  1.33 M_HI, but samples every cloud (all of the flux, M_HI) inside the truncation radius R_t = 4 R_g. The mock's gas
  surface density is then 1 / f higher than the planted law assumes (f = 1 - (1 + x) e^-x = 0.91 at x = 4; 0.80 at
  FMX1's x = 3), so a correct fit of such a mock reads Delta < 0 for a gas-dominated disc: part of RHC1's -0.11 law-mock
  bias may be the generator, not the fit. `mock5.py` keeps RHC1's generator unchanged except that the planted g_N is the
  truncated disc's own (`fm.disc_gN` on the truncated profile normalised to 1.33 M_HI), and adds the K1V offset.
  (b) *Mock size.* "Half major extent of the 3-sigma mask" is read as r98 = the 98th percentile of |major-axis offset|
  over the mask footprint (kinematic PA), deconvolved by the beam's half width: R_HI = sqrt(r98^2 - (bmaj/2)^2).
  (c) *Grid fits.* At each grid i the 3-D fit is started twice (warm start from the neighbouring grid i with V scaled by
  the sin i ratio, and a cold start from the line width) and the lower chi2 kept, to avoid local minima in PA.
  (d) The record's AGC 114905 C+D cube is fitted after the freeze beside the 11 Gault cubes as information (K0 is
  information by section 4); the Gault cube of AGC 114905 counts in the word.

- **v5a control result (frozen v5a, `fmx1_K2_v5a.jsonl`, `k2_v5a.log`): K2 FAIL.** Median |log V/V_SPARC| 0.095.
  DDO 154 0.009 (i 66, SPARC 64), DDO 168 0.214 (i 69 [67, 71]; still 0.199 at SPARC's i), DDO 87 0.104 (i 33 [31, 35];
  0.015 at SPARC's i). The K1 mock run of v5a was stopped by hand after 3 of 66 mocks (a failed K2 already rules v5a out),
  and those 3 read Delta -2.5, -0.9, -2.6 with model / mask flux 1.6-2.0.

- **D2 (diagnosis of v5a, then v5b defined; committed BEFORE v5b is run on any control).** Diagnostics used only
  the v5a K2 output, Iorio+2017's published geometry (raw/iorio, hashed in RHC1) and development mocks with seeds 5 and
  7 (not control seeds, which start at 20261210):
  (i) *DDO 168:* the free PA ran to 316 deg (near the +45 deg bound) against Iorio's 272.7 and the moment-1 plane fit's
  270.9. The HI of DDO 168 is elongated at another angle (moment-0 PA 129 = 309), so an axisymmetric Sigma(R) model buys
  chi2 by turning the PA toward the morphology: V falls by cos(43 deg). Fix: the PA comes from kinematics only, a
  local-normalised 3-D fit (morphology removed, RHC1 D4 b-c) at i = 50 from 8 PA starts 45 deg apart (each +-25 deg),
  best chi2; then held fixed for the inclination grid.
  (ii) *DDO 87:* posterior i 33 [31, 35] against 43-46: delta-chi2 values of 10^3-10^4 over the grid in real galaxies,
  where the axisymmetric model is not exact, make the posterior far too narrow. Fix: temperature T = max(1, chi2_min /
  N_eff), N_eff = fit-region voxels / beam area in pixels; p(i) ~ sin i exp(-(chi2 - min) / 2T). On pure-noise mocks T
  is ~1 (no change).
  (iii) *Unconstrained outer V nodes* (DDO 154 node 7: 163 km/s; DDO 168 node 5: 139 km/s against ~55), fatal for 2-node
  HUD curves. Fix: arctan curve V(R) = V_t (2/pi) arctan(R / r_t), two parameters, evaluated at the one-beam V nodes.
  (iv) *Low-S/N masks:* on development mocks at Gault depth the 3-sigma mask of the 1-beam-smoothed cube broke into
  pieces (only one horn kept), so the centre and PA were lost by 40-115 deg. Fix: detection mask from the cube smoothed
  to 1.5 beams and 3 channels, keeping every 3-sigma component with >= 10 % of the largest's flux within 2 beams and
  150 km/s of it; centre and v_sys from that mask's flux.
  (v) *Flux quality line:* model / MASK flux is biased high when the mask holds a fraction of the flux. Fix: model flux /
  the whole fit region's flux, same 0.6-1.4 window.
  Everything else in section 2 unchanged (one-beam V nodes as evaluation radii, half-beam NNLS Sigma, the grid, the sin i
  prior, drift term, baryons, Delta, other quality lines).

- **D3 (K1L redefinition, stated openly: decided after the D2 development mocks, before any v5b control mock).** The
  development mocks (seeds 5, 7, v5b) show the control's own regime problem. Planted-deficit mocks (-0.60, narrow lines
  like the data) were recovered at -0.620 and -0.617 with tilts 63 [59, 67] for 60 and 43 [40, 47] for 45. Law-obeying
  mocks carrying each HUD's measured HI flux put that flux over a line about twice as wide (V_c 60-70 km/s), so their peak
  S/N is ~3 where the Gault cubes' is 5.7-8.9 (`fmx1_snr.json`, peak / rms inside the v5b mask). At S/N ~3 the PA and
  curve are lost (Delta -2.8 to +0.9). That is a regime the data are not in, so the frozen K1L would grade the model on
  cubes it is not used on. **Graded K1L (D3):** the same 44 mocks (seeds, set-ups, tilts as frozen), with the noise
  lowered (never raised) so that the noiseless mock's peak / rms = the template cube's peak S/N - 1 (the -1 allows for
  noise lifting an observed maximum). The frozen-noise K1L is run beside it on the same seeds and reported in full (keys
  F0-F43) as information. K1V unchanged (its mocks already sit at the data's S/N). Lines, words and the null in section 6
  are unchanged; the null uses the graded K1L's mocks. Physical note, information only: at Gault depth a law-obeying HUD
  with its measured HI mass would be a wide, faint line unless it is close to face on.

- **v5b control result:** K2 FAIL by its letter: median 0.028 (passes the 0.05 line) but DDO 87 0.105 > 0.10 (DDO 154
  0.018, DDO 168 0.032). K1L (graded, D3) PASS: 43 / 44 pass quality, B = +0.072 +- 0.020 (sd 0.130), coverage 0.70.
  K1V PASS: 22 / 22, mean -0.540, minus B = -0.611 against -0.60. MUTATE (a): K1L graded with a0 x 10 reads -0.408 and
  FAILS, as it must. Frozen-noise K1L (information): 38 / 44, mean -0.268, sd 0.93: would FAIL.

- **D4 (no v5c; v5b frozen as the last version).** Diagnosis of DDO 87 with v5b: chi2(i) at its HUD-like resolution has
  its minimum at i = 33 with delta-chi2 175 at 42 and 378 at 45 (temperature 1.4), the same for disc thickness z0 = 0.1,
  0.3, 0.6 and 1.0 kpc (development runs, information). Morphology and kinematics agree on ~33 at four beams per radius
  (RHC1 D4 found the same with other methods), against 43-46 at full resolution. No defect of the model is left to
  diagnose: a v5c that passes DDO 87 would be tuned to one control galaxy, which section 1 does not allow. So v5c is not
  defined, v5b is frozen (FREEZE.md), and by section 6 the word is NOT EVALUABLE on both footings; the HUD numbers are
  information. Direction of DDO 87's error, for the reader: tilt read LOW -> V read HIGH -> Delta read toward or above the
  law (+0.105), the opposite of a deficit.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
