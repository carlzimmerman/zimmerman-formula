# GFC1 departures (all found by an independent Opus review of `gfc1_run.py` BEFORE any GFC1 number was read)

The review read the frozen criteria (origin b2ec9fa111) and the script only; nothing had run on data except a code
smoke test whose numbers were hidden. Each fix below was made before the first real run. kappa = 1/2 and 5.41 FITTED.
Footings never pooled. Adopts nothing.

- **D1 (would have biased the slope toward REST).** The criteria say "proper motion within 3 sigma_tot of the cluster
  mean" without saying whose sigma. One cluster-wide sigma clips inner stars (larger true dispersion) harder than outer
  ones, and an untruncated likelihood then reads sigma_in low and Q high by about 4 %, largest for the nearby, high-x
  clusters: a positive slope bias the size of the signal. Fix: the cut is kept as frozen (2-D radius 3 sigma_tot with the
  cluster-wide sigma, iterated twice; the redundant per-component test is dropped), and every dispersion fit uses the
  likelihood truncated at that cut (isotropic 2-D acceptance). The twins T1 / T2 now apply the same cut to the mocks, so
  they test it.
- **D2.** The drop rule ("outer dispersion statistical error below 10 %") is applied to the bootstrap error of
  ln sigma_out, not of ln Q as first coded.
- **D3.** The NO WORD gate was missing: the rule word now becomes NO WORD unless K1 (2.25 / 2.68 exactly), T1 (>= 6/10),
  T2 (>= 9/10), M1 (<= 2/10) and M2 (> 1 %) all pass, per footing.
- **D4.** Q_N averages the model over every member radius (first coded: 20 trimmed quantiles). The average is the RMS,
  which is what the common-sigma likelihood estimates; the criteria did not name the average.
- **D5.** V1's median rh_m / rh_l is over the whole Baumgardt catalogue, as the criteria say ("catalogue median"), not
  over the 27 clusters.
- **D6 (not changed, recorded).** pmra_pmdec_corr is not used; V2 (radial / tangential, information only) fits without
  the truncation; no perspective correction. None enters the word.
- **D7 (fetch only; rows unchanged).** The first fetch stalled on omega Cen (three attempts, network errors). It was
  stopped by hand and restarted with the small cones first and the cones wider than 0.3 deg (later 0.25 deg, for M22
  after six archive errors) fetched as four exact RA / Dec quadrants about the centre and stacked. The ADQL selection
  is unchanged. `fetch/gfc1_fetch_log.txt` has every attempt and each file's sha256.
