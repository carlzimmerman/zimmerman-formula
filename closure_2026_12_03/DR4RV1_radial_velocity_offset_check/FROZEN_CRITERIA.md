# DR4RV1 frozen criteria: does the line-of-sight velocity show the DR4 wide-binary offset?

**POST HOC. Information only. No registered word changes in either direction** (the registered DR4 wide-binary labels stay
UNDECIDED on both footings). kappa = 1/2 FITTED. Canonical and alt footings never pooled; this lane's comparison is with
**Newton only and uses no a0 at all** (no footing enters). Nothing is adopted. No line of this lane may say that data
confirm, support, rule out or close anything.

Frozen before any radial-velocity difference was formed. The only script run before this file is `rv1_precount.py`, which
reads per-star radial_velocity_error, a finite-RV flag, masses, separations and vc; it forms no velocity difference.

## Disclosure

Seen before freezing: closure_2026_12_03/DR4SX1_rb_outside_2_30_kau/RESULT.md (close-pool sky-plane excess +0.038 +- 0.006),
DR4EC1_eccentricity_law_from_angles/RESULT.md (alpha = 1.39, excess +0.069 at the measured law), DR4CS1_shell_250_500pc/RESULT.md
(+0.089 in the 250-500 pc shell); DR4SX1's build output (which says sample U already carries the frozen builder's **RV screen**:
a pair is dropped when both RVs exist and |rv1 - rv2| > max(3 erv, 3 vc)). No radial-velocity difference of any pair has been
seen by this lane. The RV screen is a truncation on the very quantity fitted here, so it is **applied identically to every
mock pair** (same formula, catalogue erv, the pair's own vc).

## 1. Sample and counts (pre-count, `rv1_precount.out`)

Source: DR4SX1's sample U (git-ignored scratch CSV made by sx1_build.py from the read-only 250 pc extract; d < 250 pc
asserted there and here), per-star columns from the extract's stage_A (read-only). The extract holds radial_velocity and
radial_velocity_error only: **no rv_nb_transits, no rv_renormalised_gof, no grvs_mag** (so "RV quality" can only be the
per-star error).

Window 0.3-30 kAU: 23,308 pairs; both RVs: 13,775 (close 0.3-2 kAU 8,400; mid 2-30 kAU 5,375).
erv = hypot(e1, e2) (catalogue). vc = sqrt(G (M1 + M2) / s) with sample U's masses and projected separation.

| pool | both RV | erv<1 | erv<2 | erv<3 km/s | erv/vc<0.5 | erv/vc<1 | erv/vc<2 |
|---|---|---|---|---|---|---|---|
| close | 8,400 | 2,504 | 3,967 | 5,107 | 1,692 | **2,870** | 4,295 |
| mid | 5,375 | 1,472 | 2,399 | 3,190 | 273 | **828** | 1,535 |
| all | 13,775 | 3,976 | 6,366 | 8,297 | 1,965 | **3,698** | 5,830 |

**Primary selection (frozen): both RVs, 0.3 < s < 30 kAU, erv < vc** (signal-dominated pairs): close 2,870, mid 828,
all 3,698. Every pool is above 300, so the 300-pair NO POWER line is not met by count. Information selections: erv < 2 km/s
absolute; erv < 2 vc.

Robustness cuts (on the primary selection): (Q) drop pairs whose larger per-star RV error is in the top third of the pool's
own values; (R) drop pairs with ruwe_max > 1.0386 (DR4SX1's top-third line); (QR) both; information: (T) theta >= 4 arcsec
only (RVS-window blending).

## 2. Model (Newton, no a0)

- Velocities in a common frame: each star's 3D velocity from (ra, dec, pmra, pmdec, rv) at the pair's mean distance;
  Delta V = V2 - V1 projected on the mid-point line of sight (Delta rv_c) and the mid-point sky plane (two components).
  This removes the perspective terms of both components exactly to first order.
- Orbit library (dimensionless u = v / vc(s_proj)): DR4SX1 / wbp.make_population's sampler (a^-1.6 semi-major axes, mean
  anomaly uniform, isotropic orientation), drawn over a wide a range and kept at s_proj inside, so u is scale free; eccentricity
  law f(e) proportional to e^alpha, **alpha = 1.39 baseline** (DR4EC1), thermal alpha = 1 as a variant. 2,000,000 draws,
  seed fixed in code.
- Per pair R mocks (R = 100 point estimate, 64 inside the bootstrap): u drawn from the library; true mass = M_obs / (1 + 0.05 N)
  (the model's 5 % mass scatter); Delta rv_mock = k_RV u_z vc_true + f_err erv N(0,1) + [s(M2) - s(M1)] x c_sys;
  sky_mock = k_PM (u_x, u_y) vc_true + (sigma_a N, sigma_d N), sigma from the pairs' own pm errors x 4.74 d. RV screen applied
  to mocks exactly as to data.
- Star-dependent line shift s(M) (**PROVISIONAL, from memory, bracketed**): gravitational redshift 0.636 M/R km/s with
  R = M^0.8 (so 0.636 M^0.2) plus convective blueshift -0.35 M^3 km/s (Sun about -0.35; K/M dwarfs near 0; F stars about -0.6).
  c_sys = 1 nominal, bracket 0 and 2. A magnitude-dependent Gaia RV zero point is not modelled (caveat).
- Statistic (robust, not the variance): RV: median over pairs of |Delta rv| / sqrt(vc^2 + erv^2); PM: median of
  |Delta v_sky| / sqrt(vc^2 + sigma_a^2 + sigma_d^2) with the pipeline's cap |Delta v_sky| / vc < 6 applied to data and mocks.
  k solves model median(k) = observed median (bisection, common random numbers). Errors: bootstrap over pairs, B = 200, k_RV and
  k_PM from the same resamples (gives the error of k_RV - k_PM and of the ratio).
- Error bracket: f_err = 0.8, 1.0 (primary), 1.2. Information: f_err calibrated on noise-dominated pairs (both RVs, erv > 2 vc,
  0.3-30 kAU, k fixed at 1) and k_RV at that calibrated f_err.

## 3. Words (per pool; the headline is the "all" pool, primary selection, f_err = 1, alpha = 1.39, c_sys = 1)

sigma = bootstrap error of k_RV; sigma_d = bootstrap error of k_PM - k_RV.
- **NO POWER**: fewer than 300 pairs; or (k_PM - 1) < 2 sigma (the RV fit cannot resolve the PM-sized offset); or the
  error bracket spans both outer words (the SEEN conditions hold at f_err = 0.8 and the NOT SEEN conditions at f_err = 1.2).
- **OFFSET SEEN IN RADIAL VELOCITIES**: k_RV - 1 >= 3 sigma, |k_PM - k_RV| < 2 sigma_d, and at f_err = 1.2 still
  k_RV - 1 >= 2 sigma.
- **OFFSET NOT SEEN IN RADIAL VELOCITIES**: |k_RV - 1| < 2 sigma and k_PM - k_RV >= 2 sigma_d.
- otherwise **UNDECIDED**.
Rows reported: close / mid / all; primary and Q, R, QR; the f_err bracket; alpha thermal; c_sys 0 / 2; information selections.

## 4. Twins (mock data on the real primary pairs, their own errors, the fitted code unchanged)

- **TW1** planted 5 % scale in all three components (k = 1.05): pass if both k_RV and k_PM (all pool) are within 2 sigma of 1.05.
- **TW2** planted sky-only artefact (k_PM = 1.07, k_RV = 1): pass if k_PM within 2 sigma of 1.07, k_RV within 2 sigma of 1, and
  the word reads NOT SEEN or NO POWER (never SEEN).
- **TW3** underestimated RV errors (mock noise at 1.2 erv, fitted at f_err = 1): pass if k_RV reads above 1 by more than
  2 sigma (shows that error underestimates mimic an excess) and refitting at f_err = 1.2 returns k_RV within 2 sigma of 1.
- **TW4** mutated subset: Newton mock with the close pool's Delta rv multiplied by 1.15: pass if close k_RV >= 1 + 3 sigma and
  mid k_RV within 2 sigma of 1.
Twin failures are reported and the word is printed with "(twin TWn failed)".

## 5. Second path for k_RV

An independent estimator: unbinned per-pair likelihood with an outlier mixture, L_i(k, f) = (1 - f) mean_r N(Delta rv_i;
k u_z,r vc_true,r + sys_i, f_err erv_i) + f N(Delta rv_i; 0, sqrt(erv_i^2 + 5^2)), maximised on a grid in k (0.70-1.50,
step 0.005) and f (0-0.30), with the screen truncation applied by renormalising each component over the screened interval.
Its k_RV for the all pool is printed beside the median-fit value; agreement within 2 sigma is a gate (reported, does not
change the word).
