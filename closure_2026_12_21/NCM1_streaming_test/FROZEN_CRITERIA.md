# NCM1 FROZEN CRITERIA: can streaming (non-circular, unsteady motion) hide the outer-disc excess over form B?

2026-12-21. Committed before any script or number of this lane. Information only; no gate word moves; adopts nothing. kappa = 1/2, 5.41 and L* FITTED.
Footings canonical / alt never pooled. Rule 6 stays ADOPTED.

## 0. Known before this file (not blind)
- SUN1 (origin 154a5b4872): at 12-18 kpc Cepheids and giants lie +15.4 / +15.2 km/s above form B canonical (s = 1), +8.8 / +8.6 above alt. Outer minus inner (8-11 kpc) excess D = +15.1 +- 3.5 / +14.1 +- 3.5 for the Cepheids. No solar speed removes it.
- Mean radial speed: Cepheids by bin -1, -3, -1, +6, +2, -2, -7, -12, -10 km/s (8.5 to 17 kpc); giants -0.1 on average beyond 12 kpc. By side of the anticentre the Cepheid excess is +14.6 / +16.9 outside, +5.9 / -5.3 inside.
- A wrong solar speed looks like an azimuth slope of the radial speed, so SUN1's fits (245.3 for Cepheids at 11-18 kpc, 243.7 for giants at 12-18) already hint that the slope is small there.
- Published simulations say streaming could be large enough. Koop et al. 2024 (arXiv:2405.19028): steady, symmetric Jeans curves miss the truth by up to 15 %, likely of order 10 %; in their Sagittarius-like run they read high beyond 15 kpc and low inside.
  Yamaguchi & Baba 2026 (arXiv:2605.09373): bar streaming, +4 % inside the solar circle, sign set by the observer's azimuth. The excess here is 7 % (canonical) and 4 % (alt).
- Expectation: the measured slopes are small, so a steady pattern cannot hide it; a kick within the last 100 Myr or so may not be excluded.

## 1. Setup
Tracers, cuts, bins, frame and form B curve as in SUN1; Cepheids with SUN1's repaired weight; giants within 30 degrees with GDL1's density lengths. u = mean radial speed (outward), theta = azimuth in the direction of rotation.
E = mean of V_c - form B over a zone (OUT 12-18, IN 8-11 kpc). Joint E = mean of the two tracers with SUN1's weights.

## 2. Tests
- **T1 the missing terms.** Radial force balance without assuming a steady, symmetric disc: V_c^2 = (old estimate, with the spread about u) - R u du/dR - (V - Op R) du/dtheta - d(sigma_Rtheta)/dtheta (last term giants only). Slopes come from the same stars and
  bins as the speed. The pattern speed Op is unknown, so two families: one Op for all radii and both tracers, -10 to 45 km/s/kpc; and free waves, Omega - Op = +- kappa / m with m = 1 to 4. H = the part of the joint E_out a member removes; H_max the largest.
  sigma_H at that member: jackknife over ten sectors, half-ranges for the Sun's speed +-5 km/s and distances (Cepheids x 0.96 / 1.04, giants x 0.94 / 1.06), and the largest shift for giants within 45 or 60 degrees, in quadrature.
- **T2 the shape.** D after the correction, for every member, with its own sector jackknife.
- **T3 size.** Motion that adds E_out to the forward speed swings in and out by 1.41 E_out a quarter period (about 73 Myr) later. Compare with the rms of u in cells of 1 kpc x 20 degrees, 12-18 kpc, within 60 degrees, noise removed. Print the time window it leaves.
- **T4 a kick.** Cells of 1 kpc x 10 degrees within 60 degrees, 8-11 and 12-18 kpc, at least 5 Cepheids or 100 giants, 3 km/s added to every cell. The disc is kicked once, T = 10 to 1000 Myr ago, radially and forward, m = 0, 1, 2 with free directions, each with radial forms R and R^3,
  prior 30 km/s per amplitude, evolved by linear epicycles and damped by the giants' spread. Also free, with priors: Sun's forward +-5 and inward +-2 km/s, distances (Cepheids 7 %, giants 6 %), the giants' 1/h_nu (GDL1), baryon scale 1 +- 0.06.
  E_left(T) = the offset still needed beyond 12 kpc, with a ten-sector jackknife error.

## 3. Words, per footing
- **T1:** n = (E_out - H_max) / sigma_H. CANNOT HIDE IT if n >= 2; COULD HIDE IT if n <= 1; else PARTLY.
- **T2:** SHAPE SURVIVES if the Cepheids keep D >= 5 km/s and >= 3 sigma for every member; SHAPE HIDDEN if some member brings D below 2 sigma in both tracers; else SHAPE UNCLEAR.
- **T3**, per tracer: TOO QUIET if the rms is below half of what is needed; LOUD ENOUGH if it reaches it; else BETWEEN.
- **T4:** an age HIDES IT if E_left < 2 sigma and <= D / 3; is EXCLUDED if E_left >= 2 sigma; else UNDECIDED. A KICK COULD HIDE IT if any age above 100 Myr hides it; ONLY A FRESH KICK if only younger ones do; NO KICK FOUND if none does.
- **Lane word:** STREAMING CANNOT HIDE IT if T1 says CANNOT and T4 says NO KICK FOUND or ONLY A FRESH KICK. STREAMING COULD HIDE IT if T1 says COULD or T4 says A KICK COULD. Else PARTLY.

## 4. Checks
- KA1: without the new terms the excesses equal SUN1's (Cepheids, repaired weight, +15.70 / +9.14; giants +15.24 / +8.6) to 0.05 km/s.
- KA2: test particles, cold (10 km/s) and warm (33 km/s), in form B canonical's field with a 4 % two-armed distortion, static and turning at 35 km/s/kpc. In a 60-degree sector the static case must read wrong by >= 8 km/s without the terms and the corrected speed must
  match the true one within 1.5 km/s (mean over 12-18 kpc), for both populations and both patterns.
- KA3: T4 on a simulated disc kicked 150 Myr ago gives |E_left| < 3 km/s at 150 Myr; on an unkicked disc whose true curve is 15 km/s higher beyond 12 kpc it gives 15 +- 4 for every age above 100 Myr. If KA3 fails, T4 is NOT EVALUABLE and the lane word rests on T1 and is at most PARTLY.
- M1: with the azimuth sign flipped KA2's static case must miss by >= 8 km/s. M2: static streaming worth +15 km/s planted in the real stars must leave the corrected E_out (Op = 0) within 1 km/s of its value. M3: with azimuths shuffled inside bins the zone-mean slope must be zero within 3 sigma.
- Lean: the word rules on the values read; a false twin must fail.
