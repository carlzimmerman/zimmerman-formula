# DR4TIA1: blind hidden-companion injection through the registered pipeline (FROZEN CRITERIA)

POST HOC, information only. **The registered Gaia DR4 wide-binary label stays UNDECIDED on both footings whatever this
lane reads.** The registration (D8, `release_2026_12_02/outcome_map_dr4.out`) says of this kind of test: if run, it is
information only and changes no sigma_sys, band or verdict. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and
P9 stay ADOPTED. Adopts nothing. No sentence of this lane says the data confirm, support, rule out, prove, favour or close
anything.

Written 2026-12-05 and committed alone, before any pipeline copy is run, any sky is drawn or any injected number is seen.
Seen before freezing: the registered reading (canonical 1.1375, sigma_fit 0.0475, total 0.0629; alt 1.1575, 0.0487,
0.0572; 7,416 pairs), the registered cut flow (13,141 pairs reach cut 7; RUWE -3,178, ipd -141, mass -6, RV -273,
NSS -592, triple -19, R_chance -182, A_V -859, vtilde error -475), the record's earlier companion lanes (DR4TR1, DR4EST1,
DR4TD1, DR4PG2) and INVENTORY.md (this folder). No velocity of the sample was read for the inventory.

Owner request (decision `closure_2026_12_05/OWNER_DECISION_2026-12-05_PRIORITISE_GAMMA.md`, "Yes, prioritise γ"): take the
exact DR4 sample, replace the relative velocities with pure Newtonian orbits, inject a realistic population of hidden
companions drawn from what DR4 measures, and run the registered pipeline blind.

## 1. The registered pipeline, copied

- `pipeline_copy/wide_binary_pipeline.py` = `prep_2026/gaia_dr4_prep/wide_binary_pipeline.py` and
  `pipeline_copy/catalog_builder/build_catalog.py` = `prep_2026/gaia_dr4_prep/catalog_builder/build_catalog.py`, copied
  byte for byte (sha256 recorded). Used from the copy: `frozen_cuts` (cuts 1-14 and A_V, vtilde error, in the builder's
  order and formulas; it also computes the catalogue's sep_kAU, v_perp_kms, M1_msun, M2_msun, d_pc from the star columns),
  `vt_error_mc` (cut 15, the builder's 212-trial Monte Carlo), `ingest_csv`, `make_population`, `model_medians`,
  `bin_medians`, `fit_gamma`, `GRID`, `A0_CAN`, `A0_ALT`. The fit models are built exactly as the copy's `main()` builds them
  (rng seed 20261216; 3,000,000-pair master; canonical then alt), once, cached in `work/`.
- What each mock sky feeds the copy: a star table with the registered sample's 14,832 stars, the columns `frozen_cuts` and
  `vt_error_mc` read, mock values where the sky changes them (parallax, pmra, pmdec, phot_g_mean_mag, ruwe,
  ipd_frac_multi_peak, radial_velocity, radial_velocity_error, non_single_star) and the real values elsewhere (positions,
  l, b, every error and correlation, source_id). Pair order: the brighter mock G first (the builder's `orient`).
- Cuts not recomputed from mock stars, kept at their real outcome for these pairs (all pass): R_chance (the KDE over the
  whole extract cannot be redone per sky), A_V (no star column changes it), and the triple search's REAL neighbours
  (the cones are not re-searched). The triple search is applied to the injected companion itself (section 2).

## 2. A sky

Newtonian relative orbit, per pair (the registration's orbit law, as `make_population` and DR4NZ1's pool use it): thermal
eccentricity f(e) = 2e, mean anomaly uniform in time, isotropic orientation, semi-major axis a^-1.6, conditioned on the
pair's observed projected separation (DR4NZ1 `orbit_pool` / `draw_orbits`, 4,000,000 orbits, pool seed as DR4NZ1).
True geometry: the catalogue's d_pc, sep_kAU, pa_deg, l, b; the orbit's line-of-sight offset splits the two distances.
Barycentre motion: DR4CS1's Galactic velocity model (`systemic_draw`) with the perspective terms (DR4NZ1 D3). Each star's
proper motion = barycentre term + its share of the relative orbit (share by the two SYSTEM masses, inner companions
included) + its inner companion's photocentre motion + noise; parallax = 1 / its true distance + its companion's parallax
bias + noise; noise from each star's real 3x3 covariance (Gaia-like noise as the registration's noise model, star by star).
The relative orbit's speed uses the true total mass M1 + M2 + Mc1 + Mc2 (M1, M2 = the catalogue's masses, taken as the
visible stars' true masses); the pipeline then recomputes the masses from the mock (blended) G and the mock distance.

Inner companions (per star, the observables the pipeline uses; record's code reused, departures named):
- Draw: `tr1_core.draw_companions` (DR4TR1, read only): fraction by visible mass (0.27 below 0.6 Msun to 0.46 above 0.8,
  times the population's scale sf), log-normal period, q in 0.1-1 with power gq, eccentricity law, isotropic orientation,
  uniform phase; dynamical stability a < s / 3.
- Light: `cs1_h4.mg_of_mass_ext`; unresolved (rho < 1.2 arcsec) blends G by -2.5 log10(1 + L2 / L1); the photocentre moves
  by (beta - B) times the relative orbit; resolved, the visible star moves by -B and is unblended.
- Astrometry: 70 epochs uniform over DR4's 66 months, random along-scan angles (as DR4CS1's H4). DEPARTURE from H4: a
  5-parameter along-scan fit (position, proper motion and parallax, the along-scan parallax factor taken as
  cos(2 pi t + phi0 - psi) with phi0 uniform per star, PROVISIONAL) gives the catalogue proper-motion and parallax biases;
  the 4-parameter residual variance (H4's, as calibrated) gives the RUWE excess. DR3's 34-month fit is computed for
  information (the pipeline reads DR4 only).
- RUWE = sqrt(RUWE_0(G_blend, z)^2 + var / sigma_eff(G_blend)^2) with H4's calibrated model (`cs1_h4_calib.json`);
  every star (companion or not) gets a RUWE_0 draw.
- ipd_frac_multi_peak: set to 3 (fails cut 8) when 0.15 <= rho < 1.2 arcsec and Delta G < 4 (H4); else the real value.
- non_single_star (cut 12): 1 when var / sigma_eff^2 > D_N_any_table = 0.0575 (H4's threshold calibrated on the fraction of
  250 pc candidate components in ANY DR4 multiple-star table, the set the registered screen counts); else 0.
- Radial velocity (cut 11), PROVISIONAL: stars with a real DR4 RV only; catalogue RV = barycentre RV + the light-weighted
  reflex RV (factor beta - B on the relative orbit's line-of-sight velocity; -B if resolved) averaged over 40 epochs
  uniform over 66 months + N(0, real error); catalogue error = sqrt(real error^2 + (pi / 80) var(epoch reflex RV)). The wide
  orbit's own line-of-sight velocity is left out (|v| <= sqrt(2) v_c, below the screen's 3 v_c floor, so it never fails it).
- Triple search (cut 13) on the companion: resolved (rho >= 1.2 arcsec) with G < 20 -> the pair fails (H4).

Selection: the sky is CONDITIONED as the record's harness does (DR4CS1 D-CS1-25, DR4TR1): a pair failing any recomputed cut
(including the companion vetoes and cut 15) is redrawn (orbit, noise, barycentre, both companion draws) up to 25 rounds; a
pair still failing is LEFT OUT of the catalogue (counted), as the pipeline would leave it out. The FIRST draw's cut flow
(the copy's `flow`, all 7,416 pairs, no redraw) is the veto count reported against the real pipeline's.

Then: the surviving rows -> CSV -> the copy's `ingest_csv` -> `bin_medians` (boot 200) and `fit_gamma`, canonical and alt
separately (never pooled). Stored per sky: N, gamma-hat, sigma_fit, kappa, per footing; the median vtilde (vt < 6) and count
in the seven separation bins 2-3, 3-5, 5-7, 7-10, 10-15, 15-20, 20-30 kAU; in the mass halves (catalogue M1 + M2 below /
at-or-above the registered sample's median, a non-velocity edge); in the RUWE thirds (pair max RUWE; edges = the registered
sample's real RUWE terciles); the first-draw flow; companion bookkeeping (share of surviving stars with a companion, mean
added mass, share unresolved).

## 3. Populations (frozen here; none is tuned on any pipeline output)

| id | population | sky count |
|---|---|---|
| P-0 | no companions (the known answer) | 32 |
| P-DR4 | DR4TR1 central shapes, fraction scale sf_DR4 set by DR4's own veto rate (below) | 32 |
| P-C | DR4TR1 central: sf 1, log10 P mu 5.03 sd 2.28, q flat (gq 0), e uniform < 0.9 | 32 |
| P-HI | DR4TR1 HI corner: sf 1.5, mu 4.6, gq -0.5, e uniform < 0.5 | 32 |
| P-LO | DR4TR1 LO corner: sf 0.75, mu 5.4, gq +0.5, thermal e | 32 |

sf_DR4 (non-velocity calibration, committed with the populations before any blind sky): the 13,141 real candidate pairs that
reach cut 7 in the registered build (the copy's `frozen_cuts` on the real stage A / SF1 stage F, which must reproduce 13,141
and 9,963 exactly, gate G0c) each get companion draws on their real G, distance, catalogue-formula masses and separation;
sf_DR4 is the scale at which the model's RUWE-cut removal rate equals the real 3,178 / 13,141 = 0.2418, by linear
interpolation on the grid sf = 0.5, 1, 1.5, 2, 2.5, 3, 4 (8 draws per grid point). If the rate is not reached on the grid,
sf_DR4 = 4 and this is stated. The same calibration also prints the model's ipd and NSS rates against DR4's (checks, not
fitted). The detected part's period, eccentricity and mass-ratio shapes are NOT built from DR4 (not on disk,
INVENTORY.md section 4); P-DR4 keeps the central shapes.

Sky count reasoning: the sky-to-sky scatter of gamma-hat is about the fit error, 0.045-0.05, so 32 skies give a mean to
0.009 or better (the 0.01 target). If the run will not fit the ~5 h budget, the sky counts are cut in a departure committed
before the affected stage.

## 4. Known answer and twins (all evaluated in the comparison; the known answer is printed before the blind run)

- G0a: the copy's command line on the registered CSV prints 1.1375 +- 0.0475 / 1.1575 +- 0.0487 (byte-level fit identity).
- G0b: the copy's `frozen_cuts` on the REAL star columns of the 7,416 pairs keeps all 7,416 through cuts 1-14 and reproduces
  the registered CSV's sep_kAU, v_perp_kms, M1, M2, d_pc to 1e-9 relative.
- G0c: the copy's `frozen_cuts` on the real stage A / SF1 stage F reproduces the registered flow through RUWE (13,141;
  9,963).
- KA (known answer, per footing): over the P-0 skies, |mean gamma-hat - 1.000| <= max(0.02, 2 SEM). Reported with the
  full distribution (mean, sd, 16/50/84 %, share within +-1 sigma_fit of 1.000). If KA fails on a footing, every word on
  that footing is NO WORD.
- TB (planted boost, no companions; 24 skies per footing): the pipeline's declared shape gamma_of_y(g_true / a0, 1.10,
  y_extN(a0)) at each orbit's true 3-D separation, a0 of the footing read; passes if |mean - 1.10| <= max(0.02, 2 SEM).
- T2 (fraction doubled; P-C with sf 2; 24 skies): passes if its mean gamma-hat exceeds P-C's by more than 2 combined SEM
  on that footing, and its first-draw companion-veto count exceeds P-C's.
- TV (shuffled veto; P-C draws with each star's veto inputs - RUWE excess, NSS flag, ipd flag, RV offset, resolved-triple
  flag - each permuted independently across the 14,832 stars; 16 skies): passes if its mean first-draw companion-veto count
  differs from P-C's by more than 3 sqrt(P-C's mean count).
- A failing twin makes every population's word NO WORD on the footing(s) it concerns (TB per footing; T2, TV both).
- Veto check (companion populations only): the first-draw combined removal by the companion vetoes (RUWE, ipd, RV, NSS,
  triple, sequential as the copy's flow) as a share of pairs reaching cut 7, against the real pipeline's 1 - (9,963 /
  13,141)(9,822 / 9,963)(9,543 / 9,816)(8,951 / 9,543)(8,932 / 8,951) = 0.320; a population whose ratio model / real lies
  outside [0.5, 2.0] gets NO WORD (veto counts fail). P-0 is the known answer and gets its word without this check.

## 5. Blind run and comparison

- `tia1_blind.py` writes every injected sky's numbers to `work/` json files and prints only counts and timing, never a
  gamma-hat or a median. The run's outputs are committed unread (as a summary json written without printing).
- `tia1_compare.py` runs once, after the criteria, the pipeline copy, the known answer, the injection code and the blind
  outputs are committed. Per population and footing it reports: gamma-hat mean, sd, SEM, 16/50/84 %; the share of skies
  with gamma-hat >= registered, >= registered - 1 total sigma, >= registered - 2 total sigma (total sigma 0.0629 / 0.0572);
  the seven separation bins' excess (sky median / P-0 mean median - 1) against the data's, with z per bin = (data - pop
  mean) / pop sd and chi2 over the seven bins; the same for mass halves and RUWE thirds; the first-draw veto counts per cut
  against the real pipeline's; companion bookkeeping.

## 6. Words (per population and footing; frozen numeric lines)

Let q = share of the population's skies with gamma-hat >= the registered gamma-hat; chi2_7 = the seven-bin statistic above;
pass_bins = chi2_7 below the chi-square(7) value at p = 0.0455 (14.37, two-sigma equivalent).
- NO WORD: KA fails on that footing, or a twin concerning that footing fails, or (companion populations) the veto check fails.
- COMPANIONS REPRODUCE THE REGISTERED READING: 0.16 <= q <= 0.84 and pass_bins.
- COMPANIONS REPRODUCE THE GAMMA-HAT, NOT THE BIN PROFILE: 0.16 <= q <= 0.84 and not pass_bins.
- COMPANIONS FALL SHORT: q < 0.16; stated by Delta = registered - pop mean, in gamma-hat, in units of the pop sd and of the
  registered total sigma.
- COMPANIONS OVERSHOOT: q > 0.84; stated the same way.
Below 2 kAU: the registered sample has no pairs there; that excess needs a second pair set through the same cuts and is
NOT EVALUATED here (stated in RESULT).

## 7. Limits (to be stated plainly in RESULT)

The audit says what a stated population does to the registered pipeline; it cannot say what the true population is. Both
readings are given at equal strength with what cuts against each. Every population number, the detector model (H4), the
5-parameter fit's parallax factor and the RV model are PROVISIONAL. Statistical errors only.

## 8. Machine rules

At most 2 processes, `caffeinate -i nice -n 17`, at most 2.5 GB resident each; `memory_pressure` >= 30 % free before each
heavy stage; free disk >= 154 GB (decimal) before each stage and every few skies (pause otherwise); `work/` git-ignored,
under 3 GB. Chunked, atomic (tmp + rename), resumable per sky, SIGTERM exits cleanly. No network. Every later change goes
in DEPARTURES.md, committed alone before it is used, saying which numbers had been seen.
