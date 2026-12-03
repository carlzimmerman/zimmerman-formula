# DR4EC1 frozen criteria: the eccentricity law measured from separation-velocity angles, and the excess r_b against a data-driven Newton

**POST HOC, information only. No weight for any registered label** (the registered DR4 wide-binary labels stay UNDECIDED on
both footings). kappa = 1/2 and 5.41 FITTED. Footings (canonical a0 = 9.36e-11, alt 1.13e-10) never pooled. Rule 6 stays
ADOPTED. Nothing is adopted. No line of this lane says that data confirm, support, rule out or close anything: it prints
measurements, distances from templates and the pre-declared words below.

Written and committed alone before any script of this lane's run exists and before any angle, alpha or recomputed r_b is
formed. The only computation made before freezing was a model-only check with no data (noise-free folded-angle histograms
for f(e) ~ e^alpha at alpha = 0, 1, 2: alpha = 1 gives a flat distribution of the folded angle, alpha = 0 rises toward 90 deg,
alpha = 2 falls), used to design twin TD below.

## 1. Question and inputs

DR4SX1 (`closure_2026_12_03/DR4SX1_rb_outside_2_30_kau/`) measured r_b against Newton + noise + perspective with thermal
eccentricities and found +0.0377 +- 0.0063 at 0.3-2 kAU and +0.0545 +- 0.0090 at 2-30 kAU; thermal vs flat moves every bin by
about 0.12. This lane measures f(e) ~ e^alpha from the same pairs (method of Hwang, Ting and Zakamska 2022, cited from
memory, PROVISIONAL: no network) and recomputes Newton with it.

- Sample: DR4SX1's sample U (`real_research/data/widebinaries/dr4_extract_bulk/sx1/sx1_sample_U.csv`, sha256 d33195d2...,
  23,524 pairs, every pair d < 250 pc; asserted in code before any velocity is formed). Star columns from
  `real_research/data/widebinaries/dr4_extract/stage_A.npz` and `stage_G_corr_primary.npz` (read only). No network, no new
  data. Nothing at d >= 250 pc is given a velocity, proper-motion difference, angle, vtilde, r_b or gamma; nothing under
  `real_research/data/widebinaries/dr4cs1_shell/` is opened.
- Word bins: DR4SX1's 12 bins 0.3-0.5, 0.5-0.75, 0.75-1, 1-1.5, 1.5-2 (close pool) and 2-3, 3-5, 5-7, 7-10, 10-15, 15-20,
  20-30 kAU (wide pool). 30-40, 40-50, 50-100 kAU: information only.
- Measured r_b and its error per bin: DR4SX1's own (`sx1_results.json`, measured "all" and the information subsets), checked
  equal to a recomputation with DP8's `sepbins_data` (check K1 below).

## 2. The angle

For each pair: separation unit vector s = (sin PA, cos PA) in (East, North) with PA = the builder's position angle of star 2
from star 1 (east of north, `pa_deg`); relative proper motion dmu = (pmra1 - pmra2, pmdec1 - pmdec2) in the same (East =
alpha* = RA cos Dec, North = Dec) axes (Gaia's pmra already carries cos Dec). Folded angle gamma = arccos(|s . dmu| / |dmu|)
in [0, 90] deg (the fold makes it independent of the sign conventions of either vector; under time reversal the angle
distribution is symmetric about 90 deg). Histogram: 18 bins of 5 deg.

Signal-to-noise cut (frozen): dmu / sigma_dmu >= 5, with dmu and sigma_dmu from the builder's `delta_mu_and_sigma` (El-Badry
eq. 3-4) on the pair's catalogue errors. The same cut is applied to every mock draw with that draw's mock dmu. Information
rows: S/N >= 10, and the mock proper-motion errors x 1.3 (DR4NZ1's inflation scale).

## 3. Forward model and fit

- Orbit sampler: DR4SX1's `orbit_pool_x` / `draw_orbits_x` (DR4NZ1's maths, semi-major-axis range 0.15-200 kAU per the
  u^0.6 weighting) extended with f(e) = (1 + alpha) e^alpha. The likelihood engine draws from DR4SX1's flat-e pool (4,000,000
  orbits, seed as DR4SX1) and reweights each draw by w_alpha(e) = (1 + alpha) e^alpha (exact importance weights: the pool's
  per-pair normalisation cancels in the per-pair conditional). Check K7: reweighted histograms equal directly simulated ones
  (pools built with alpha = 1 and alpha = 2) within Monte Carlo error (Pearson p > 0.001 for every bin).
- Mock observables: DR4SX1's `mock_x` (DR4NZ1's per-pair noise with each star's full parallax-pm covariance, the perspective
  terms with the measured RV or DR4CS1's velocity-model draw), conditioned on DR4SX1's `cut_ok` (cuts 3, 4, 5, 6, 9 and stage
  C's two pair-search conditions) and on the S/N cut.
- Per pair i in a separation bin, K draws with K = max(300, ceil(1.2e6 / n_bin)) (so at least 1.2 million orbit draws enter
  every grid point of every bin). Per-pair conditional histogram h_i(alpha) = weighted histogram of the passing draws,
  normalised per pair. Model for a set of data pairs = mean of their h_i. lnL(alpha) = sum over the data pairs of
  ln model(alpha)[bin of gamma_i]. Grid alpha = -0.8 ... 3.0, step 0.05. alpha-hat = grid maximum refined by a parabola;
  error = half the width of the lnL >= max - 0.5 interval (asymmetric bounds printed). A pair with no passing mock draw is
  dropped (counted). Per bin, pooled close (sum of the 5 bins' lnL) and pooled wide (7 bins).
- Goodness of fit per bin: Pearson chi2 of the 18-bin data histogram against n x model(alpha-hat), 16 dof (printed).
- Mock-noise check: alpha-hat from the even and the odd draws separately; printed.

## 4. Newton with the measured alpha, the excess and the rise

- Newton r_b(alpha): DR4SX1's conditioned mock skies (R = 64, its rejection on `cut_ok`, its r_b against the extended thermal
  model's medians, VTCAP) built with pools of 4,000,000 orbits at alpha = -0.5, -0.25, ..., 2.5 (13 values; alpha = 1 is
  DR4NZ1's thermal pool, alpha = 0 DR4SX1's flat pool), seeds 20261207000 + k; linear interpolation in alpha. Check K2: at
  alpha = 1 the per-bin Newton equals DR4SX1's within 3 x its combined Monte Carlo error in every bin.
- Headline (frozen): one alpha per pool. Excess per bin D_j = r_b,meas - Newton_j(alpha-hat_pool); stat error = DR4SX1's
  r_b error and the mock mean's error; pooled with inverse-variance weights. The alpha error is propagated as
  0.5 x |E(alpha-hat + sigma) - E(alpha-hat - sigma)| of the pooled excess E, added in quadrature (correlated within a pool,
  independent between pools). Rise = E_wide - E_close, errors in quadrature.
- Secondary: per-bin alpha (each bin's own Newton and alpha error), pooled the same way. Footing: Newton and the angle fit do
  not depend on a0; footings enter only through the boost twins (TB), which are run on both and never pooled.

## 5. Words (pre-declared; per footing they are the same number, since no a0 enters)

- Close pool (0.3-2 kAU), z = E_close / sigma: **OFFSET EXPLAINED BY THE MEASURED ECCENTRICITY LAW** if |z| < 2; **OFFSET
  REMAINS** if z >= 3; else **UNDECIDED** (a z <= -2 is UNDECIDED with its sign printed).
- Rise, z = (E_wide - E_close) / sigma: **RISE PRESENT** if z >= 3; **NO RISE** if |z| < 2; else **UNDECIDED** (sign printed).
- A word stands only if the frame gate and every biting twin pass; otherwise "NO WORD (twin failed); the rule alone gives X".

## 6. Frame gate (before any alpha is printed)

- F1: the position angle recomputed from stage_A's ra, dec of the two stars equals `pa_deg` for every pair (max |diff| < 1e-6
  deg, mod 360), and both vectors are formed in (RA cos Dec, Dec).
- F2: in noise-free, no-perspective mock draws, the folded angle computed from the mock's (dE, dN) and (sin PA, cos PA)
  equals the folded angle of the projected orbit-frame vectors (max |diff| < 1e-6 deg).
- DR4AN1 (`closure_2026_12_02/DR4AN1_split_direction_null/RESULT.md`) is cited for the kind of frame defect this gate guards.

## 7. Twins (each a full mock sky of sample U at its own seed, conditioned and S/N-cut like the data, fitted with the same
engine; pass marks frozen)

- TA (planted alpha): skies with alpha = 0.3, 1.0, 1.7 (Newton). Pass: for each planted value, |alpha-hat - alpha_p| < 2 sigma
  in at least 10 of the 12 word bins, and in both pools.
- TB (planted boost leaves alpha unchanged): with alpha = 1 and the same seeds as an alpha = 1 Newton sky, plant the declared
  shape (T at 1.1375 canonical, 1.1575 alt) and the bare law (ARA5's B_M1, both footings), as DR4SX1 builds them. Pass:
  |alpha-hat(boost) - alpha-hat(Newton)| < 1 sigma (pool error) in both pools, for all four.
- TC (hidden-companion degeneracy, reported, no pass mark): DR4SX1's COMP (0.10 km/s per axis on a random half) and its TW2
  setting (0.30 km/s per axis on every pair) planted on alpha = 1; the shift of alpha-hat per bin and per pool is reported as
  a degeneracy.
- TD (90 deg rotation destroys the fit): because alpha = 1 gives a flat folded-angle distribution that a 90 deg rotation maps
  onto itself, the biting version is run on the alpha = 0.3 sky of TA: rotate dmu by 90 deg before forming gamma. Pass:
  rotated alpha-hat differs from 0.3 by >= 3 sigma in both pools. The data's rotated fit is printed as information.
- TE (mutated bin caught): on the alpha = 1 sky of TA, replace bin 0.75-1 kAU's angles with those of an alpha = 2.5 sky.
  Caught if that bin's alpha-hat differs from the inverse-variance mean of the other four close bins by >= 3 sigma, and no
  other word bin differs from the mean of the rest of its pool by >= 3 sigma.
- Second path (independent code, no shared functions, no imports from this repository): its own Kepler solver, orbit
  geometry, u^0.6 semi-major-axis weighting, per-pair Gaussian proper-motion noise with pmra_pmdec_corr (no perspective, no
  cut conditioning beyond S/N >= 5), its own histogram likelihood on the same grid, for bins 0.5-0.75 and 5-7 kAU of the data.
  Pass: |alpha2 - alpha1| < 1.5 sigma1 in both.

## 8. Consistency row (information)

Width ratio q75/q25 of vtilde (vtilde < VTCAP) in the close pool: DR4SX1 measured 2.214 +- 0.021 (thermal model population
2.113, flat 1.914). Printed: the conditioned Newton mocks' median r_b and q75/q25 at the measured close alpha, the data's
values, and (data - mock) / sigma for each, with the plain statement whether alpha from the angles reproduces both or an extra
broadening is still needed.

## 9. Information rows (no words)

RUWE cleanest third (ruwe_max <= 1.0127) and top third (> 1.0386) (DR4BT1's edges), angular separation >= 4 arcsec: pooled
alpha per pool and the excess against Newton at that alpha. S/N >= 10. Mock errors x 1.3. 30-100 kAU bins. RPC1
(`closure_2026_12_02/RPC1_resolved_pair_newtonian_control/RESULT.md`: thermal share 0.91 +- 0.14, gamma between the thermal
and flat models at 50-400 AU) is cited for the same ambiguity.

## 10. Compute and housekeeping

`caffeinate -i nice -n 17 python3 -I -B`, at most 5 processes, peak memory under 6 GB, checkpoints on disk. Later changes go
only in an append-only `DEPARTURES.md`. Outputs: `ec1_run.py`, `ec1_results.json/.out`, `ec1_second_path.py/.out`,
`RESULT.md`.
