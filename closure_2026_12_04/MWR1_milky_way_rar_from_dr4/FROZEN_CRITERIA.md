# MWR1 FROZEN CRITERIA: the Milky Way as a radial acceleration relation from the self-built Gaia DR4 curve

Written 2026-12-04, before any MWR1 code and before any MWR1 number. Committed alone.
**POST HOC with respect to the Gaia DR4 release. Information only.** The curve is self-built by this project and is not
independent of the theory's author. No registered label and no gate word changes. kappa = 1/2 and the share 5.41 are
FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## 0. Inventory (read before this file was written; no new number)

- **Curves.** (a) MWD1 design B primary file `closure_2026_12_03/MWD1_milky_way_decision_design/run/mwd1_dr4_mwb1.json`:
  36 bins, 6.25-24.65 kpc, R0 8.178, `sigma_stat` 1.5-10.7 km/s (random part plus the bracket half-ranges added per bin,
  Amendment A1.5), `norm_frac` 0.0160 (the coherent normalisation term; 3.44 km/s at R0, about 1.5 %). Random-only twin
  `mwd1_dr4_mwb1_random_only.json` (0.2 km/s per bin near R0). 19 bracket files in `run/fragile/` (R0, v_y, distance
  x0.98 / x1.02, DR4 GSP-Phot distances, wedge, h, HNU, z, trim, quality). (b) The release-day SB1 file
  `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/sb1_dr4_mwb1.json` (39 bins, norm_frac 0.03),
  read by KDR4. Both are read-only here.
- **Distance scale.** MWD1 (RESULT section 3, `run/g1a_info.out`): Zhang distances agree with DR4 corrected parallaxes
  to 0-2 % inside 13 kpc and run long beyond (4 % at 13-14 kpc rising to 23 % at 21-22 kpc). The validated range is
  therefore R < 13 kpc (data frame).
- **Baryons.** CFG553's census baryons, built by CFG532's head from CFG514 / CFG516: B1 = McMillan17 stars (5.43 +- 0.57e10
  census) plus gas, with the stellar scale s in the sealed band 0.895-1.105 (MWB1, LFL1 and MWD1 minimise s over this
  band; KDR4 used five fixed values across it). Declared variants: B2 (6.0e10), B2b (7.3e10), B3 (short disc 2.15 kpc).
- **Form B as the record applies it to the Milky Way.** CFG553's RM-v curve: a round cold component
  M_c(r) = r^2 nu(g/a0) g / G - M_bar(<r) from the in-plane Newtonian field g, added to the disc's own field, with
  nu = nu_mono = 1/(1 - exp(-sqrt y)). The kernel inside the record's Milky Way form B curve is therefore the galaxy
  kernel nu_RAR, not the simple kernel that g^2/(a0 + g) = g_N gives pointwise. Both are read here (section 3).
- **"Best a0 1.09e-10".** It is not LFL1's: LFL1 fits no a0. It is KDR4's (`closure_2026_12_02/KAP1_kappa_from_dr4_mw_curve/`):
  the RM-v curve with a0 = A0[footing] x kappa / 0.5 on the release-day 39-bin file, B1 at s = 1, covariance stat + 2 %
  floor + 3 % normalisation; kappa_best 0.580 / 0.4825, i.e. a0 1.086e-10 / 1.090e-10. **It did quote intervals**, in
  kappa: 68 % at s = 1 0.4975-0.6775 / 0.4125-0.5600 (a0 about 0.93-1.27e-10 / 0.93-1.27e-10), and a B1 envelope over the
  five s values 0.4675-0.7350 / 0.3875-0.6075.
- **Kernel line.** KLP1 RESULT: t* = 0.0664 dex (canonical), 0.0786 dex (alt); the Sun's quadrupole weight at y 0.9-1.8
  (canonical, 16-84 %). Survivor kernels tabulated in `klp1_survivors.csv` (nu on a log10 y grid).
- **Glide.** QAC1: g_R = 2.668 +- 0.120e-10 m/s^2 (total error), at R0 8.122.

## 1. Data, frame, covariance

- Headline curve: the MWD1 primary file. Radii rescaled to the model frame R x 8.122 / 8.178, as MWB1 does.
- **Headline radius range: bins with data-frame R < 13.0 kpc** (MWD1's validated range). The full 6-27 kpc range (model
  grid) is a sensitivity row at no weight, and so is the GSP-Phot distance file over the full range.
- Covariance in V, MWB1's: C = diag(sigma_stat^2 + (0.02 M)^2) + (norm_frac V)(norm_frac V)^T, with M the model curve.
- g_obs = V^2 / R. The RAR table prints g_obs with its diagonal error propagated from C (2 sigma_V / V).

## 2. Baryons

- g_bar(R) = |g_N| in the plane (z = the grid's first cell centre, as CFG532) of the B1 mix s x stars + gas. Linear in s.
- **Prior: uniform on the sealed band 0.895 <= s <= 1.105** (the record's treatment), marginalised by integration, never
  tuned. Sensitivity rows: Gaussian s ~ N(1, 0.105) untruncated; s fixed at 1; the variants B2, B2b, B3 at their own
  normalisation (information).

## 3. Estimands

(i) **a0 from the Milky Way alone**, on a grid in ln a0 (flat prior), s marginalised, posterior median and 68 / 95 /
99.73 % equal-tail intervals. Three readings of the law, each its own row, never pooled:
- **A (galaxy kernel):** g_obs = nu_RAR(g_bar / a0) g_bar pointwise (the record's "ALG" kind).
- **B (form B as the record applies it to the Milky Way):** CFG553's RM-v curve with a0 free (the KDR4 construction).
- **B' (form B's law read pointwise, information):** g = (g_N + sqrt(g_N^2 + 4 a0 g_N)) / 2.
The a0 estimate depends on no footing. Each footing's value (9.36e-11, 1.13e-10) is a reference point; its distance is
z = (ln a0_footing - ln a0_median) / (the 68 % half-width on that side).

(ii) **The kernel band, per footing (a0 fixed at the footing).** y_i = g_bar,i(s = 1) / a0. Bins in y (fixed now):
y < 0.32; 0.32-0.9; **0.9-1.8 (the Sun's bin)**; 1.8-4; > 4; empty bins are printed empty. Model:
ln g_obs,i = ln[nu_RAR(y_i(s)) g_bar,i(s)] + ln(10) d_b(i), one free d_b per occupied bin (flat priors), s marginalised.
Fit in ln g with the covariance propagated linearly from C (floor evaluated at V); given s the model is linear in the
d_b, which are marginalised analytically; the s integral is done on a grid. Reported per bin: d median, 68 % and 95 %
intervals, and the largest departure allowed at 95 %, max(|lo95|, |hi95|).
A geometry line is printed beside the band: log10(g_RMv / g_ALG) at each headline point at s = 1, the size of the
difference between the record's disc construction and the pointwise reading of the same kernel.

## 4. Calibration (before any new reading; on mocks and on KDR4's own inputs)

- **K1:** the lane's RM-v code, on KDR4's file and KDR4's covariance (norm 0.03) at s = 1, reproduces KDR4's a0
  (1.086e-10 canonical-kappa route, 1.090e-10 alt-kappa route; one a0 since a0 is footing-free here) to 1 %.
- **K2:** 400 mocks per footing (truth: reading A, a0 = that footing, s uniform on the band, noise from C at the truth,
  headline radii): mean (ln a0_med - ln a0_true) / sigma_68 within +-0.2; the 68 % interval covers 63-73 %.
- **K3:** 400 mocks per footing, truth nu_RAR (no plant): the 95 % interval of the Sun's bin excludes 0 in at most
  5 % + 3 binomial sd of mocks. With a planted d = +0.066 dex over the Sun's bin (y 0.9-1.8, close to the brief's y 1-2,
  chosen to coincide with the bin): mean recovered d within 0.2 sigma of 0.066; if the forecast (section 5) says
  READABLE, the plant must be flagged (95 % interval excludes 0) in at least 50 % of mocks.
- Any K FAIL -> the word of the estimand it calibrates is NO WORD (calibration).

## 5. Forecast (printed and committed before the data are read for the new estimands)

From the same mock machinery: expected (median over mocks) 68 % relative error on a0 (reading A), and expected 95 %
half-width of d in the Sun's bin, each (a) with s marginalised and (b) with s fixed at 1. Also the error budget by term,
by switching terms off one at a time (contribution = sqrt(sigma_full^2 - sigma_without^2)): curve statistics (random-only
sigma), curve systematics (the bracket part of sigma_stat plus norm_frac), model floor (2 %), baryons (s band); the
distance scale as a coherent mode from the bracket files' half-difference (V_x1.02 - V_x0.98) / 2 (a property of the
systematic, read from files MWD1 has already published). The forecast reads R, sigma_stat, norm_frac and these
difference vectors only; it reads no V for the new estimands.
- **a0 READABLE** if the expected 68 % error (s marginalised) <= 6.5 %.
- **kernel READABLE (per footing)** if the expected 95 % half-width in the Sun's bin (s marginalised) < t*.
- If NOT READABLE the data run is still made (the owner asked for the numbers) and the word follows the rule of
  section 7, printed with "the forecast said the line could not be reached".

## 6. Twins (must bite) and second path

- **T1:** the curve V x 1.05: a0 (reading A) moves up; |Delta ln a0| within a factor 0.5-2 of the linear expectation
  2 ln 1.05 / <d ln g / d ln a0> (weighted mean at the data's points).
- **T2:** s fixed at 0.895 and at 1.105: a0 moves down as s rises, by within a factor 0.5-2 of the budget's baryon term
  (linear).
- **T3:** mocks (100 per footing) made with KLP1's Sun-safe survivor kernel (C_canonical_B1_0.1 on canonical,
  C_alt_B1_0.15 on alt): predicted flag = |mean log10(nu_surv / nu_RAR) over the Sun's bin| > forecast 95 % half-width;
  PASS if (flag rate >= 50 %) equals the predicted flag.
- **Second path:** a0 (reading A) by profile likelihood in g-space (continuous minimisation over s, linearised g
  covariance, Delta chi2 = 1 interval); the central values agree within 0.3 sigma with the primary.

## 7. The data run (once) and the words

Prints: the RAR table (R, y on each footing, g_obs, error, g_bar at s = 1); a0 (A, B, B') with intervals and z from each
footing; the kernel band by bin per footing; sensitivity rows (full range, GSP-Phot, Gaussian prior, s fixed, B2, B2b,
B3, random-only errors, distance bracket files); the glide row (g_obs at R0 8.122 from QAC1; y, implied nu, implied d with
s marginalised and its sigma, per footing; information).

Words, per estimand (no other word):
- **a0 (readings A and B):** THE MILKY WAY SEPARATES THE FOOTINGS (naming the one outside 3 sigma) if exactly one
  footing lies outside the 99.73 % interval; DOES NOT SEPARATE THE FOOTINGS otherwise (if both lie outside, this is
  printed beside the word); NO WORD (calibration) if K1 or K2 fails.
- **kernel (per footing):** THE MILKY WAY EXCLUDES A t* DEPARTURE AT THE SUN'S y if the 95 % interval of d in the Sun's
  bin lies inside (-t*, +t*); ALLOWS A t* DEPARTURE otherwise; NO WORD (calibration) if K3 fails.
- Beside every word: the error budget (curve statistics, curve systematics, distance scale, baryons) and what would
  shrink the largest term.

## 8. Limits stated now

- KLP1's t* concerns a departure somewhere on 0.1 <= y <= 30; this lane reads only the Milky Way's own y range and only
  the Sun's bin carries the word.
- The pointwise reading of a kernel in a disc is not single-kernel QUMOND; the geometry line shows how large the
  difference is for the record's own disc construction.
- Never compared with a halo fitted to the same curve.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
