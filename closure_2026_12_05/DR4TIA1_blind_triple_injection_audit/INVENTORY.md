# DR4TIA1 inventory: what DR4 multiplicity information is on disk for the registered sample

POST HOC, information only. The registered Gaia DR4 wide-binary label stays UNDECIDED on both footings whatever this lane
reads (canonical 1.1375, fit error 0.0475, total 0.0629; alt 1.1575, 0.0487, 0.0572; 7,416 pairs). kappa = 1/2 and 5.41
FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing. Written before the criteria; no velocity column
was read for it (counts of ids, RUWE, ipd, G and RV presence only).

## 1. The sample's stars (registered CSV + `dr4_extract/stage_A.npz`, read only)

- 7,416 pairs, 14,832 distinct stars. 11,917 stars carry a DR4 `radial_velocity`; 4,784 pairs have RVs on both stars
  (these are the pairs the RV screen, cut 11, can act on).
- Per-star columns on disk: `ruwe` (sample quantiles 5/25/50/75/95/100 %: 0.957, 0.986, 1.007, 1.030, 1.080, 1.397),
  `ipd_frac_multi_peak` (max 2 in the sample), `phot_g_mean_mag` (3.2-17.0), `radial_velocity_error`, the 3x3 astrometric
  covariance (with `stage_G_corr_primary.npz`).
- `non_single_star` is not a stage-A column; the registered NSS screen (cut 12) is the A17 union of the counted tables,
  applied by `dp6_with_a17.py`.

## 2. DR4 multiple-star tables (`dr4_extract/nss_ids/`, fetched for 45,944 candidate component ids, G5)

Only source_id (and solution_type, secondary id or flag) per row. **No period, eccentricity, semi-major axis, mass ratio,
mass function, K amplitude or epoch data is on disk for any star in these tables.**

| table | rows (candidate components) | sample stars | sample pairs |
|---|---|---|---|
| nss_two_body_orbit (+_supp) | 6,717 (+121) | 0 | 0 |
| nss_acceleration_astro (+_supp) | 445 (+13) | 0 | 0 |
| nss_multiple_orbits (+_supp) | 318 (+20) | 0 | 0 |
| nss_non_linear_spectro | 44 | 0 | 0 |
| nss_resolved_pair (+_supp) | 271 (+1) | 0 | 0 |
| rvs_two_body_orbit | 1,445 | 0 | 0 |
| rv_* (3 tables), resolved_pair_orbit, nss_vim_fl, bh_two_body_orbit | 30, 1, 1, 0 | 0 | 0 |
| nss_masses (diagnostic, not counted) | 4,215 | 0 | 0 |
| nss_multiplicity (diagnostic, not counted) | 1,296 | 225 | 222 |
| optical_pair (diagnostic, not counted) | 851 | 204 | 201 |

The counted tables touch no sample star (they are the veto). Solution-type counts for the candidates are in
`release_2026_12_02/G8_a17.json` (e.g. nss_two_body_orbit: Orbital 2,494, OrbitalAlternative 2,414, SB1 852,
AstroSpectroSB1 768, SB2 119; acceleration solutions 458).

## 3. Other DR4 multiplicity data on disk

- `closure_2026_12_02/BMS1_.../data/bms1_dr4_masses.fits`: gaiadr4.nss_masses joined to gaia_source, 39,367 systems with
  parallax > 4 mas, G < 17, |b| > 15 and m2 not null: m1, m2 (so a mass ratio), flux ratio, method, flag. No period.
  These are DETECTED systems (selection set by DR4's detection), not a census.
- `closure_2026_12_02/RPC1_.../data/rpc1_dr4_pairs.fits`: 44,460 resolved pairs from nss_resolved_pair (separation in AU,
  proper-motion differences, jitter). Resolved companions only, not the hidden inner companions this audit needs.
- The registered build's cut flow (`release_2026_12_02/G8_primary_build.json`): 13,141 pairs reach cut 7; RUWE removes
  3,178, ipd 141, mass 6, RV screen 273, NSS screen 592, triple search 19, R_chance 182, A_V 859, vtilde error 475
  -> 7,416. These are DR4's own veto counts for these candidates.
- DR4CS1's detector calibration (`cs1_h4_calib.json`, from DR4 field and candidate tables, non-velocity): field fraction
  with RUWE >= 1.4 0.0625; fraction of 250 pc candidate components in DR4's astrometric tables 0.0302, in any table 0.0497;
  the RUWE scale c_R per G band and the detection thresholds D_N (astrometric) and D_N_any_table that reproduce them.
- Literature summary numbers (PROVISIONAL web reads, `DR4LIT4 .../SCAN.md` items 3-4): more than 3.6 million orbital
  solutions, about 0.5 million orbital candidates, 3.3 million acceleration or jerk solutions; 22.8 million resolved
  pairs. Counts only; no distribution usable here.

## 4. What a "population drawn from DR4's own statistics" can and cannot be built from, without a fetch

CAN: the companion FRACTION's scale, by requiring the injected population to reproduce DR4's own veto rates for these
candidates (the RUWE-stage removal rate 3,178 / 13,141 at cut 7, with the NSS and ipd rates as checks), through the
record's DR4-calibrated detector model; the detected-binary mass-ratio distribution (nss_masses), but only for detected
systems, whose selection is not modelled here.

CANNOT: the period, eccentricity and mass-ratio distributions of the UNDETECTED companions of these stars. They are not on
disk (no periods anywhere; no orbital elements for any candidate). P-DR4 therefore keeps the record's central shapes
(log-normal period mu 5.03, sd 2.28 in log10 days; flat q in 0.1-1; uniform e < 0.9) and takes only its fraction from DR4.

## 5. Needs the owner's GO (fetch; not done)

1. nss_two_body_orbit, nss_acceleration_astro, nss_non_linear_spectro and rvs_two_body_orbit ORBITAL COLUMNS (period,
   eccentricity, a_thiele_innes / semi-amplitude, mass function, significance, flags) for the 45,944 candidate component
   ids: the detected part's period and eccentricity distributions for these stars.
2. The same tables over a field control at 250 pc (non-sample stars of matched G and colour), to model DR4's detection
   efficiency in period and mass ratio (needed to extrapolate the detected part to the undetected part).
3. Epoch astrometry / epoch RV for a calibration subset (DR4 publishes them), to replace the PROVISIONAL along-scan and
   RV-epoch models used here.
