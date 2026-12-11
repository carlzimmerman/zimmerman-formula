# WB3D1 FROZEN CRITERIA: the bare law, binary by binary, on the public 36-binary sample with 3-D velocities

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
Committed alone, before any velocity of the sample is read by this lane. POST HOC with respect to the paper: section 9.

## 0. Question

Does the record's bare law, g_N = g^2 / (a0 + g), with the Milky Way's external field and no parameter fitted to wide
binaries, describe the 3-D relative velocities of the public "highest-quality" sample of 36 wide binaries (arXiv:2601.21728v5;
data Zenodo 10.5281/zenodo.22803893; `DATA_MANIFEST.md`), binary by binary, and can the sample tell it from Newton?
Newton is also what the record's adopted screened theory predicts for these pairs (gamma_v - 1 = 8.1e-6, gate G2's row),
so the Newton row stands for both. Footings canonical (a0 = 9.3603e-11 m/s^2) and alt (1.1312e-10 m/s^2), never pooled.

## 1. Samples (frozen in `sample_ids.csv`)

- **S36 (the word's sample):** the 36 rows of the paper's Table 2 with a merit. No row is cut for its velocity.
- **S34 (beside):** S36 without rows 3 and 59, the two pairs the paper's abstract names as above the Newtonian escape velocity.
- **S75 (beside, information):** all 75 rows of the basic-cut table.
Data file: `gaia_purewb_3D_valueadded_basic75_corrected.csv` (the paper's corrected values). Per binary the lane reads the
projected separation `s[kau]`, the masses, the sky positions, and two velocity data with their errors: the sky-plane
relative speed `vp` (`vp_err`) and the relative radial velocity `vr` (`vr_err`). The `gridsol` tables and the columns
`e`, `e0`, `e1` are not used. v_c = sqrt(G_N M_tot / s) is recomputed in SI.

## 2. Model of one binary

Orbit and priors as in the authors' code (read as text, never run): Kepler ellipse; eccentricity prior (1 + alpha) e^alpha
on (0.001, 0.999), alpha = 1; phase uniform in time; isotropic orientation; mass factor fM Gaussian, mean 0, sigma
0.021 dex; no further weight on the semi-major axis (this is a prior a^-1 at fixed projected separation). A draw is an
orbit point rotated isotropically; it gives, in units of v_c at the draw's own projected separation, the sky-plane speed
u_p and the signed line-of-sight velocity u_r, the ratio r / s of 3-D to projected separation and the cosine of the angle
between the separation vector and the line of sight.

Gravity: the squared speed of the Kepler orbit at the draw is multiplied by 10^fM and by
G_eff / G_N = 1 + lambda (B_f(x, mu) - 1), with x = r / r_M, r_M = sqrt(G M_tot 10^fM / a0_f), and mu the cosine of the
angle between the draw's 3-D separation vector (its sky part along the observed direction from star A to star B) and
the direction to the Galactic centre. B_f is the radial force boost of a point mass M_tot in a uniform external field
from the record's multipole QUMOND solver (`closure_2026_12_03/ARA5_dr4_shape_test/ara5.py`, class `Solver` with its
helper `legendre`, executed from source into a namespace; nothing is written beside it) with the bare law's
nu(y) = 1/2 + sqrt(1/4 + 1/y) and the external field in the ACTUAL-field reading: the observed field 1.778e-10 m/s^2 is
the actual field, so the Newtonian field inside nu is eta_N = x_e^2 / (1 + x_e), x_e = 1.778e-10 / a0_f:
**1.2444 canonical, 0.9606 alt**. lambda = 0 is Newton; lambda = 1 is the bare law. Nothing else is free.

Likelihood of one binary: the average over the draws of the product of two Gaussians, one on vp / v_c (error
vp_err / v_c) and one on vr / v_c (error vr_err / v_c). Outliers: no system is cut; the likelihood is
(1 - f_out) Z_bound + f_out Z_out with f_out = 0.05 and Z_out the density of a relative velocity uniform in the 3-D ball
of radius 5 v_c (density 3 u_p / 250 in (u_p, u_r) on u_p^2 + u_r^2 <= 25), convolved with the same errors; the same
under every hypothesis. Numerics (library size, histogram or direct sums) are the numbers agent's choice, stated before
any real velocity is read, under the rule that the likelihood of every binary used rests on an effective sample size of
at least 1,000 draws or on a template whose bins are finer than a third of that binary's errors; a binary that cannot
meet it is listed, and more than 3 such binaries in S36: NOT EVALUABLE.

## 3. Statistics

- T_f = sum over the sample of ln Z_i(lambda = 1) - ln Z_i(lambda = 0), per footing f.
- lambda-hat_f: the maximum of sum ln Z_i(lambda) on the grid -1 to 3, step 0.05, with the interval where twice the
  log-likelihood drops by 1.
- Calibration on mocks of the actual configurations (each binary's separation, masses, sky position and errors; orbits
  and outliers drawn from the model of section 2): 2,000 mock data per binary under Newton and 2,000 under the bare law,
  per footing; the distribution of T for a sample from 100,000 sums of independent per-binary draws.
  p_N = fraction of Newton samples with T >= T_obs; p_L = fraction of bare-law samples with T <= T_obs. Where a fraction
  rests on fewer than 5 samples the Gaussian tail with the mocks' mean and standard deviation is used, and said.
- **Order, binding:** the mock stage runs first and writes `wb3d1_forecast.out` and `wb3d1_forecast.json` (known answers,
  the distributions of T, the expected separation in sigma, the chance that a bare-law sample gives Newton EXCLUDED and
  the chance that a Newtonian sample gives the bare law EXCLUDED, for S36 and S34) BEFORE the code reads `vp` or `vr`.
  If the chance that a bare-law S36 sample gives Newton EXCLUDED is under 0.5, UNDER-POWERED is printed beside every word.

## 4. Labels and words (per footing, on S36; never pooled)

Labels with one-sided lines 3 sigma (0.00135) and 2 sigma (0.02275):
Newton EXCLUDED if p_N <= 0.00135; DISFAVOURED if p_N <= 0.02275; else ALLOWED. The bare law the same with p_L.

| bare law | Newton | word |
|---|---|---|
| ALLOWED | EXCLUDED | **SEPARATES ON THE BARE LAW'S SIDE** (a hit awaiting re-check, not a pass) |
| ALLOWED | DISFAVOURED | **LEANS TO THE BARE LAW, NOT SEPARATED** |
| ALLOWED | ALLOWED | **NOT SEPARATED** |
| DISFAVOURED | ALLOWED | **LEANS TO NEWTON, NOT SEPARATED** |
| EXCLUDED | ALLOWED | **SEPARATES ON NEWTON'S SIDE** |
| neither ALLOWED | | **NEITHER FITS** (lambda-hat printed: above 1 the boost is larger than the bare law's) |

Suffixes: **RESTS ON TWO SYSTEMS** if S34's word differs from S36's; **FRAGILE** if a bracket of section 7 changes the S36
word. **NOT EVALUABLE** if a known answer fails, a mutation does not bite, or the rule of section 2 fails.
Where a line is met or missed narrowly both numbers are printed unrounded.

## 5. Known answers (all before `vp` or `vr` is read)

- K0: the orbit sampler: on 1,000 draws vis-viva and the angular-momentum magnitude hold to 1e-10; a direct Newtonian
  two-body integration (own integrator) of three synthetic binaries reproduces position and velocity at the sampled
  phase to 1e-8 relative; the Newtonian library's mean of u_p^2 + u_r^2 equals (pi/4)(1 - <e^2>/2) exp((0.021 ln 10)^2 / 2)
  with <e^2> = (0.999^2 + 0.001^2)/2, that is 0.59013, to 0.2 %.
- K1: Newtonian mocks of S36 (300 samples): mean lambda-hat within 0.3 of 0; the interval of section 3 covers 0 in at
  least 0.55 of samples.
- K2: bare-law mocks of S36 (300 samples, each footing): mean lambda-hat within 0.3 of 1; coverage of 1 at least 0.55.
- K3: with nu = 1 (B = 1) T is 0 to 1e-12.
- K4: eta_N = 1.2444 / 0.9606 to 1e-4; the solver's sphere-averaged velocity boost sqrt(B_avg) at x = 0.1, 0.5, 1, 2, 3:
  canonical 1.0049, 1.0958, 1.1781, 1.1813, 1.1815; alt 1.0049, 1.0969, 1.2097, 1.2176, 1.2180 (the design read's
  values) to 5e-4; with eta_N = 1e-6 its sphere-averaged force boost at x = 10^0.5, 1, 10^-0.5 equals nu(1 / x^2) to 1e-3.
- K5: v_c recomputed in SI from M_tot and the file's s equals the file's `vc` to 0.5 % on every row (no velocity read).
- K6: calibration: of 2,000 held-out Newtonian S36 samples at most 0.05 have p_N <= 0.02275; of 2,000 held-out bare-law
  samples at most 0.05 have p_L <= 0.02275 (each footing).
- K7: T of one fixed mock S36 sample from two independent libraries (seeds 1, 2) agrees to within a quarter of the
  Newtonian mocks' standard deviation of T.

## 6. Mutations (outputs `wb3d1_MUT.out`, `wb3d1_MUT.json`; one-sided)

- M1: `vp` and `vr` of S36 multiplied by 1.5: p_N must be at most 0.00135.
- M2: `vp` and `vr` of S36 multiplied by 0.7: p_L must be at most 0.02275.

## 7. Brackets (S36, each footing; a changed word gives FRAGILE) and beside rows

B1 eccentricity alpha 0 and 1.39; B2 f_out 0 and 0.15; B3 mass sigma 0.042 dex; B4 semi-major-axis prior a^-1.6 (weight
(a / s)^-0.6 on each draw); B5 the uncorrected file; B6 the external field: the pipeline's inversion eta_N 1.4647 / 1.1513,
and the observed field 2.078e-10 (eta_N by section 2's formula); B7 the sphere-averaged boost B_avg(x) in place of B(x, mu).

Beside, no word: S34 and S75 with their own labels; a constant boost (G_eff / G_N = 10^(2 Gamma), Gamma on the grid -0.3
to 0.5, step 0.005) on S36 and S34 with its interval, printed beside the paper's 0.102 (+0.028, -0.021) and
0.042 (+0.027, -0.024) (the paper's rows carry an acceleration cut and use the direction of the velocity, which this lane
does not); the reference hypothesis G_eff = 1.4 G_N; the per-binary table of ln Z(1) - ln Z(0); the count of systems
whose speed exceeds sqrt(2 B_avg) v_c under each hypothesis (counted, never cut).

Combination row, frozen now, information only, no word: z_N = the Gaussian quantile of 1 - p_N (S36 and S34) combined with
the registered Gaia DR4 distance from Newton with its full error (+2.19 canonical, +2.75 alt) as (z_DR4 + z_N) / sqrt 2.
The DR4 label stays UNDECIDED whatever this row prints; the two samples share Gaia astrometry for at most 36 of 7,416 pairs.

## 8. Compute and files

One thread per process, `nice -n 15`, at most two processes (another lane is running), part files, clean stop on SIGTERM;
at most 3 CPU hours: if the projection exceeds it, brackets B5, B4, B3 are dropped in that order and the word carries
BRACKETS INCOMPLETE. Files in this folder: `wb3d1.py`, `wb3d1_parts/`, `wb3d1_forecast.out`, `wb3d1_forecast.json`,
`wb3d1.out`, `wb3d1.json`, `wb3d1_MUT.out`, `wb3d1_MUT.json`, `run_wb3d1.txt`, `NUM_RESULT.md` (numbers agent);
`VERDICT.md` (lead). The data stay in `_external_data/` outside version control; the code reads them with `python3 -I`.

## 9. Limits and what was seen before this freeze

- POST HOC: the paper's combined values were read before this freeze (Gamma 0.102 and 0.132 for the 36; 0.042, 0.057 and
  0.085 without the two pairs), and the lead formed a rough average of them with the registered DR4 value. No velocity of
  any of the 75 rows and no statistic of them has been read by the lead. The design read saw the first rows of the
  authors' `gridsol` tables (velocity-derived fits) and of the 306-row radial-velocity compilation (none of the 75) and
  formed no statistic.
- Two velocity data per binary are used (sky-plane speed, line-of-sight velocity); the direction of the sky-plane
  velocity relative to the separation and the line-of-sight separation, which the authors' fit also uses, are not.
- The boost is applied to a Kepler orbit at each point (the registered pipeline's fixed-orbit convention); the orbit in
  the law's own potential is not integrated. The solver is QUMOND with the bare law's nu; the chain's field equation is
  of AQUAL type (the record's pooled values differ by at most 0.005 in gamma_v between the two). Total-mass composition.
  One uniform external field, the Sun's, for every pair.
- The sample, masses, radial-velocity corrections and error inflation are the authors'. The literature is contested:
  several groups read Newton from Gaia wide binaries, and a 2026 re-analysis of these 36 reads Newton (answered by the
  authors in arXiv:2610.40388).
- The closure statement of 2026-12-02 calls 1.1614 / 1.1917 the bare law's anchors; they come from the exponential kernel
  through the 2-D estimator. The bare law's own estimator-level rows on record are 1.1667 / 1.1986 (AQUAL) and
  1.1616 / 1.1972 (QUMOND). This lane uses none of them: it uses the per-binary boost of section 2.
- Gates G2 and G15 keep their words whatever the outcome. A word on the bare law's side is a hit awaiting re-check.

Disclosed expectation: the design read's mock-only forecast (speed only, random rows) is a separation of 2.1 / 2.4 sigma,
so the expected S34 word is LEANS TO THE BARE LAW or NOT SEPARATED; on S36 the paper's values suggest Newton EXCLUDED with
the suffix RESTS ON TWO SYSTEMS, and the bare law may be DISFAVOURED from above.
