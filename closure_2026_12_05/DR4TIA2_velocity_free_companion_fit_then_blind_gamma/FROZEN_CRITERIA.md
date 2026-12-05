# DR4TIA2 frozen criteria: fit the companions without pair velocities, then predict gamma-hat once, blind

**POST HOC, information only. The registered Gaia DR4 wide-binary label stays UNDECIDED on both footings** (canonical 1.1375,
fit error 0.0475, total 0.0629; alt 1.1575, 0.0487, 0.0572; 7,416 pairs) whatever this lane reads. The registered pipeline's
output has been seen by every lane. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts
nothing. A residual is not a measurement of gravity; a reproduction does not show that gravity is Newtonian.

Committed alone, after `INVENTORY.md` (f5bbf8d4b4) and before any fit, any companion simulation whose observables were read,
and any sky. Seen before this commit: the real observables of `INVENTORY.md` and its re-labelling (missing-RUWE shares by solution type); one timing run of the stage-1 simulator at the
record's central population on the fit half, whose observables were NOT printed (0.36 s per mock, 0.22 GB resident). Every
change after this commit goes in `DEPARTURES.md`, each entry committed alone before it is used.

## 0. Protection of the velocity-free stages

Stage-1 and stage-2 code is every file named `tia2v_*.py`. None may form, read or import a pair's relative proper motion,
relative velocity, scaled velocity, r_b or gamma. `tia2v_audit.py` fails if any `tia2v_*.py` file contains one of these
tokens (substring match unless marked word-only): vtilde, v_perp, vperp, v_sky, vsky, r_b (word-only), rb_stat, gamma,
dmuE, dmuN, delta_mu, pmra, pmdec, pm3a, pm3d, pm4a, pm4d, dv_kms, radial_velocity, Xc (word-only), R_chance,
wide_binary_pipeline, build_catalog, frozen_cuts, vt_error, wide_binaries_dr4, tia1_lib, tr1_core, cs1_h4 (word-only; the
H4 calibration json is read as numbers), cs1_harness, cs1_mocks, td1_lib, ts1_lib, ts2_lib, ts3_lib, fm1_lib, fa2_lib, sx1_,
tia2g_; or if it imports anything other than the standard library, numpy, scipy, astropy, `tia2v_*` modules and DR4RW1's
`rw1_model` (whose folder is the only sys.path insertion allowed besides the lane folder). Twins that must bite: a planted
forbidden token, and a planted forbidden import, in a copy under work/. The stage-1 and stage-2 runners also refuse to start
unless the audit passes. Allowed: a star's own DR3-to-DR4 motion-change significance S (DR4PMA1's column with kscale and the
DR3 covariance terms), RUWE, ipd, NSS membership, photometry, positions, parallaxes, and the stage-F pair index arrays a, b.

## 1. Observables (defined in `INVENTORY.md`; computed by `tia2v_lib.observables`, the same function for real and mock)

The 25 fitted shares: miss_G0-2, t1.15_G0-2, t1.4_G0-2, t2.5_G0-2 (stars whose partner is >= 10 arcsec away, finite RUWE),
ipd2_G0-2 (finite RUWE < 1.4), astro_G0-2, S3, S5, R35, R75. Plus four pair-level flow numbers checked in stage 2 only:
pair_miss, pair_ruwe14_finite, pair_ipd2_after_ruwe, pair_astro_after_ipd. Fit on the fit half (6,650 pairs); stage-2 check
on the held-out half (6,481 pairs); halves fixed in the inventory.

## 2. The model (velocity-free; `tia2v_lib.simulate`)

**Population, the frozen family** (the record's DR4TR1 conventions otherwise): per star a companion with probability
min(1, sf x interp(M, [0.6, 0.8], [0.27, 0.46])); log10 P (days) ~ Normal(muP, sdP); q on [0.1, 1] with density q^gq;
inner eccentricity uniform on [0, 0.9] (circular below 12 d); random orientation and phase; kept only if a < s / 3.
**Detector nuisance:** lgain, the log10 of a factor on the companion's RUWE excess (it moves RUWE and the astrometric
listing together; the record's H4 gain c_R and threshold D_N were tuned with the central population, so the fraction and the
gain are partly degenerate in RUWE and listing; S and the ridge do not depend on the gain).

| parameter | prior (uniform) | the record's ten populations (DR4TR1) |
|---|---|---|
| sf | 0 to 3 | 0.75-2 (TW2 at 2) |
| muP | 2.5 to 7.5 | 4.6-5.4 |
| sdP | 0.8 to 3.2 | 2.28 |
| gq | -1 to 2 | -0.5 to 0.5 |
| lgain | -0.5 to 0.5 | 0 |

**Signatures** (DR4TIA1's companion_orbits arithmetic, re-typed): 70 DR4 epochs over 5.5 yr, random scan angles; 4-parameter
residual variance -> excess = var x (a_mas fac)^2 / sig_eff^2 (H4's sig_eff with c_R by G band); 5-parameter DR4 and
4-parameter DR3-window photocentre motions; the parallax term; resolved at rho >= 1.2 arcsec; light ratio from the record's
extended mass-luminosity relation.
**Conditioning on candidacy:** a pair whose draw fails the parallax-consistency or parallax-S/N cut (true parallax from the
pair distance, noise from each star's own parallax error, plus the companion's parallax term) or holds a resolved companion
with G2 < 20 (the triple search and stage D take such systems out before or at the candidates) is redrawn, up to 25 times.
**Detector:** RUWE = max(sqrt(core^2 + 10^lgain x excess), partner blend) with DR4RW1's Gaussian core by G, BP-RP and
|ecliptic latitude| and DR4RW1's blend draw (partners are >= 8 arcsec away); astrometric listing if 10^lgain x excess > D_N
(0.182, H4). **Missing RUWE is modelled as the DR4 data model prescribes (INVENTORY re-labelling): replacement of the
single-star solution**, separate from the RUWE >= 1.4 stage: a detected astrometric binary has its astrometry replaced (RUWE
null, ipd 0) with the half's own measured share of listed components lacking a RUWE (fit half 0.744; it folds the jerk
solutions and alternative orbits that keep single-star astrometry), and an undetected star with the half's own measured
unlisted share by G bin (about 0.005: crowded-field, environment, two-parameter); the replacement rate against period, mass
ratio and magnitude is then what the fit learns through sf, muP, sdP, gq and lgain from the listing and replacement shares;
the RUWE, ipd and listing statistics after the replacement stage use only stars that kept single-star astrometry; ipd > 2 if the companion is at
0.15 <= rho < 1.2 arcsec with G2 - G < 4 (the record's H4 rule; DR4RW1 could not calibrate ipd below 1.5 arcsec) or by the
partner's blend; a missing RUWE reads ipd 0. S = |z + L3^-1 dmu43 / sqrt(kscale)| with z ~ N(0, I2) (DR4TS1's mock_S), for
stars with an S entry. Ridge offset = (faint-side width at the star's colour) x N(0, 1) + the companion's lift.
Known limits carried: no spectroscopic-listing model (263 stars, 1 %); no RV screen (pair velocity); DR4RW1's stated failures
(field core V0 in 5 of 38 checks, close-pair core +0.005 to +0.011 at 4-10 arcsec, small-angle blend of physical pairs); the
ridge width includes metallicity and age spread; real masses come from luminosities that include real companions.

## 3. Stage 1: the fit

**Distance (frozen):** chi2 = sum over the 25 shares of (o - s)^2 / (2 p (1 - p) / n + (0.10 o)^2), p = max(o, 1/n), n the real
count of the cell (the factor 2 carries the mock's own binomial noise at the same n; 0.10 o is the model floor).
**Sampler:** round 1, 8,000 scrambled Sobol points (scipy qmc, seed 20261205901) in the prior box, one mock each (seed
20261205900000 + i). Round 2, 4,000 points from the normal with the round-1 mean and covariance weighted by
exp(-(chi2 - chi2_min) / 2), covariance x 4, truncated to the box. Posterior: importance weights exp(-chi2 / 2) / q with
q the defensive mixture (8,000 uniform + 4,000 truncated normal, each normalised). If the effective sample size is below 50,
round 3 adds 4,000 points from the round-2 weighted normal (covariance x 4) to the mixture. No further rounds.
**Report:** chi2_min and its dof (20), posterior mean, sd, 16/50/84 % of each parameter, the correlation matrix, the ESS.
**Which observable sees which periods (frozen procedure, run in stage 1):** on the fit half, for log10 P (days) cells of 0.5
dex from 0 to 8 and q cells [0.1, 0.3), [0.3, 0.5), [0.5, 0.7), [0.7, 1.0], every star gets one companion drawn uniformly in
the cell (inner e as above, a < s / 3 required; lgain 0). Per cell, the share of companions SEEN by each signal, noise-free:
RUWE excess alone reaching 1.4 (sqrt(1 + excess) >= 1.4), astrometric listing (excess > D_N), S signal |L3^-1 dmu43 /
sqrt(kscale)| > 3, ridge lift >= 0.35 mag, and selected out (resolved with G2 < 20); ipd (rule) reported but NOT counted.
**The unconstrained range W_U** = the cells where the share seen by any counted signal is below 0.20. f_hi = 2 x the share of
fit-half stars that hold a companion of the record's central population (sf 1, muP 5.03, sdP 2.28, gq 0) inside W_U.

## 4. Stage 2: checks before any gamma

- **KA1 / KA2 (known answers):** mock "real" observables of the fit half at truth (sf, muP, sdP, gq, lgain) = (1, 5.03, 2.28,
  0, 0) and (0.6, 4.4, 1.6, 0.8, 0.2) (seeds 20261205950, 20261205951), fitted with the same bank and weights. PASS if the
  posterior mean of sf, muP and gq are each within 2 posterior sd of the truth. Both must PASS.
- **PPC (held-out half):** 200 draws resampled from the posterior, each simulated on the held-out half (its own measured
  missing shares and ridge). z = (o_held - mean_pred) / sqrt(p (1 - p) / n + sd_pred^2 + (0.10 o)^2). PASS if |z| <= 3 for
  all 25 shares and the 4 flow numbers.
- **Twin DF (fraction doubled):** the posterior mean with sf x 2, 50 mocks of the held-out half, the same z. It must FAIL
  (some |z| > 3).
- If KA1, KA2 or the PPC fails, or DF does not bite: lane word **NO WORD (THE DETECTOR MODEL DOES NOT FIT)** (or NO WORD (THE
  CHECKS HAVE NO POWER) if only DF fails to bite); no gamma is formed; the failing observables and their z are reported.

## 5. Stage 3: the blind prediction (only if stage 2 passes)

Skies of the registered sample as DR4TIA1 built them (its sky, conditioning and fit code, copied into `tia2g_base.py` with
the pipeline copy in this lane's ignored `pipeline_copy/`, made by `make_pipeline_copy.sh` and checked against DR4TIA1's
sha256 values), with these changes: the companion population is the fitted one (per sky one posterior draw, resampled by
weight, seed fixed); the detector is section 2's (DR4RW1 core and blend, 10^lgain on the excess, listing at D_N feeding the
NSS screen, missing RUWE for listed stars at the fit half's share and the base share otherwise, the H4 ipd rule; DR4TIA1's
RV-screen model unchanged); the wide orbits come from the measured eccentricity law f(e) ~ e^alpha with alpha 1.371 (DR4EC1
wide pool; central) or thermal (alternative), pool size and seed as DR4TIA1's.

| set | skies | population |
|---|---|---|
| PRED-C | 64 | posterior draws, alpha 1.371 (the prediction, low end of the bracket) |
| FIX-C | 24 | posterior mean, alpha 1.371 (sky-to-sky scatter alone) |
| HI-C | 48 | posterior draws + invisible companions in W_U at f_hi per star (log P and q uniform over W_U's cells, ipd forced off, every other effect computed), alpha 1.371 (high end of the bracket) |
| PRED-T | 48 | posterior draws, thermal (alternative law) |
| SCAN | 4 x 16 | posterior draws + invisible W_U companions at 0.1, 0.2, 0.3, 0.5 per star, alpha 1.371 (information) |
| TBP-c / TBP-a | 24 each | posterior draws + planted boost 1.10 (DR4TIA1's template, per footing), alpha 1.371 (twin) |
| TB0-c / TB0-a | 16 each | planted boost 1.10, no companions, alpha 1.371 (twin reference) |
| P0C / P0T | 16 each | no companions, alpha 1.371 / thermal (normalisation; P0T is the machinery check) |

Stored per sky and footing, unprinted: gamma-hat, its fit error, kappa, the group medians (seven separation bins, the two mass
halves at the registered median total mass, the three RUWE thirds at the registered terciles), the first-draw cut flow, and the
companion shares. `tia2g_blind.py` prints only progress and counts.

**Machinery check (in the comparison):** P0T mean gamma-hat within 0.02 of DR4TIA1's P0 (0.993 canonical, 0.992 alt). If not,
word NO WORD (MACHINERY) for that footing.
**Twin TBP:** mean(TBP) - mean(PRED-C) must be within 2 combined standard errors + 0.02 of mean(TB0) - mean(P0C), and above 0.
If not: NO WORD (TWIN FAILED) for that footing.

**Comparison (one script, committed before it runs, run once), per footing, never pooled:** the prediction's mean, sd and
2.5 / 16 / 50 / 84 / 97.5 % from PRED-C; sky-to-sky sd from FIX-C; posterior width sqrt(max(0, var(PRED-C) - var(FIX-C)));
the same for HI-C (the bracket) and PRED-T (alternative). q = share of skies >= the registered value. Residual = registered -
mean, error sqrt(registered total^2 + sd_pred^2), and that in sigma, at each bracket end. Secondary patterns: the data's group
medians from the registered CSV (bootstrap sd, 200 resamples, seed 20261205990) against each set's mean and sd:
z = (data - mean) / sqrt(sd_pred^2 + sd_boot^2); and kappa (the data's fit kappa against the skies'). Excesses are shown
relative to P0C.

**Words (per footing; alpha 1.371 the central case; thermal printed beside, not part of the word):**
- **COMPANIONS FITTED WITHOUT VELOCITIES REPRODUCE THE REGISTERED READING**: the registered value lies between the 16th
  percentile of PRED-C and the 84th percentile of HI-C, AND every secondary z (7 separation bins, 2 mass halves, 3 RUWE
  thirds, kappa) is within +-2 at PRED-C or at HI-C (all at the same end).
- **A RESIDUAL REMAINS**: the registered value is above the 97.5th percentile of PRED-C AND of HI-C. Its size in gamma-hat
  and in sigma at both ends is given.
- **DEPENDS ON THE UNCONSTRAINED COMPANIONS**: above the 97.5th percentile of PRED-C but not of HI-C. Given with W_U's period
  range and the share of pairs that would have to carry a W_U companion (from SCAN, linear interpolation of the mean to the
  registered value; information).
- **NO WORD**: anything else (inside the 68 % band but a secondary z beyond 2; between the 84th and 97.5th percentiles; below
  the 2.5th percentile of HI-C), or a failed machinery check or twin, or stage 2 failed (section 4). The reason is stated.

## 6. Machine rules

At most 2 processes, `caffeinate -i nice -n 17`, <= 2.5 GB resident each; memory_pressure >= 30 % free, swap not rising across
two reads, free disk >= 157 GB before each stage and every few minutes inside the fit (checked every 500 mocks); chunked,
resumable, SIGTERM-safe; work/ under 2 GB. No network.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
