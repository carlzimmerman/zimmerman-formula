# DR4TIA2 result: companions fitted without pair velocities, then (not) a blind gamma-hat

**POST HOC, information only. The registered Gaia DR4 wide-binary label stays UNDECIDED on both footings** (canonical 1.1375,
fit error 0.0475, total 0.0629; alt 1.1575, 0.0487, 0.0572; 7,416 pairs). kappa = 1/2 and 5.41 FITTED. Footings never
pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing. A residual would not have been a measurement of gravity; a reproduction
would not have shown that gravity is Newtonian.

## Word, per footing

- **canonical: NO WORD (THE DETECTOR MODEL DOES NOT FIT)**
- **alt: NO WORD (THE DETECTOR MODEL DOES NOT FIT)**

The best companion population cannot reproduce the held-out half's pair-velocity-free observables (9 of 29 beyond 3 sigma).
Stage 3 did not run, so no sky was drawn and no gamma-hat was formed. The failure itself is the lane's answer: it shows which
detector terms the record's model lacks (section 3).

Commits: inventory f5bbf8d4b4 and data-model addendum bed0026309; criteria alone 825cdced1c; departure D1 alone 080497cb37;
velocity-free code with audit and twins 58f6a00eb4; stage-1 read-out and stage-2 code d2fa59d1fb (committed before either ran); results
d9ab903741; stage-3 code, never run, 3d998704fc.

## 1. Protection of the velocity-free stages

- `tia2v_audit.py` PASSES on every `tia2v_*.py` file. That covers all stage-1 and stage-2 code: no pair relative motion, no
  relative velocity, no vtilde, r_b or gamma, no pipeline or record module that forms them, and no registered CSV.
- Both planted twins BITE: a planted token and a planted import each make the audit fail. The runners refuse to start
  unless the audit passes.
- The candidate set was rebuilt from per-star columns and the stage-F pair index arrays only. Cuts 1-6 reproduce the
  registered flow exactly (13,141). The mass range leaves 13,131 pairs.
- The RV screen and the triple search are not observables of this lane: they compare pair or third-star motions.

## 2. Stage 1: the fit (fit half, 6,650 pairs, 25 shares)

**Departure D1.** It was committed alone before any bank mock, after two smoke mocks had been seen. It adds two detector
nuisances:
- lDN: the listing threshold, separate from the RUWE gain. H4's D_N sits at a RUWE of about 1.09.
- eps_ipd: the efficiency of the uncalibrated H4 ipd rule.

**Bank.** 16,000 mocks in three rounds; round 3 ran under the frozen ESS rule. chi2_min is 138 for 18 dof (the model floor
of 10 % is included).

**Posterior.** The importance-sampling ESS is 7.3, so the posterior is effectively a handful of bank points. Its errors
are not credible widths, and the correlations of about +-1 between all parameters show the same thing.

| parameter | posterior mean +- sd | 16 / 50 / 84 % | prior |
|---|---|---|---|
| sf | 1.79 +- 0.06 | 1.72 / 1.80 / 1.84 | 0-3 |
| muP (log10 d) | 4.32 +- 0.11 | 4.19 / 4.34 / 4.41 | 2.5-7.5 |
| sdP | 2.85 +- 0.09 | 2.75 / 2.87 / 2.92 | 0.8-3.2 |
| gq | -0.02 +- 0.07 | -0.08 / -0.03 / 0.07 | -1 to 2 |
| lgain | 0.480 +- 0.003 | **at the prior wall (0.5)** | -0.5 to 0.5 |
| lDN | 1.15 +- 0.01 | the threshold about 14x H4's | -1 to 1.5 |
| eps_ipd | 0.08 +- 0.02 | the H4 ipd rule mostly switched off | 0-1 |

Reading the fit as a whole:
- It wants many companions (sf about 1.8, against the record's central 1) and a broad period distribution.
- It wants the largest RUWE gain the prior allows and a listing threshold 14 times higher than H4's.
- It wants the ipd rule mostly off.
- It still misses the bright-star listing and replacement, the RUWE >= 2.5 tail, S and the upper ridge.

These numbers describe what a misfitting model does. They are not a measured companion population.

### Which observable sees which periods

Noise-free signal shares per (log P, q) cell on the fit half, at the frozen detector (`tia2v_post.out`):

| period range | what sees it |
|---|---|
| log P 1.5-4.5 d (about 1 month to 90 yr) | RUWE and astrometric listing: above 0.5 of companions at q 0.3-0.7 from log P 2.0 to 4.0 |
| log P 2.0-5.0 d (about 0.3-270 yr) | S (DR3-to-DR4 motion change): above 0.5 from log P 2.5 to 4.5 |
| any period below resolution | the ridge, for q >= 0.7 only (0.72 of such companions) |
| log P >= 6.0 d (rho >= 1.3 arcsec) | selection: resolved companions with G2 < 20 are taken out before the candidates (stage D and the triple search) |
| log P 4.5-6.0 d (0.15-1.2 arcsec) | only the H4 ipd rule (0.22-0.85 of companions), which DR4RW1 could not calibrate and which the fit switched mostly off |

**The unconstrained range W_U** (cells where every counted signal sees fewer than 20 % of companions) has 13 cells:
- log P 0-1.5 d at q < 0.7 (1-30 day companions, not massive). These shift the wide orbit only through added mass.
- log P 4.5-6.0 d (about 90-2,700 yr; 0.15-1 arcsec at these distances) at q < 0.3 (log P 4.5-6.0) and q 0.3-0.7
  (log P 5.0-6.0).

The second range is the one that matters for the velocities: these are slow, unresolved, not-bright companions, which kick a
wide orbit and are invisible to RUWE, S, the listing and the ridge. The frozen bracket for it was f_hi = 0.092 invisible
companions per star (2 x the record's central population's 0.046 share in W_U). It was never injected, because stage 3 did
not run.

## 3. Stage 2

| check | result |
|---|---|
| KA1 (truth = the record's central population) | PASS: sf 1.07 +- 0.27, muP 5.30 +- 0.65, gq 0.26 +- 0.13 (+1.98 sd); ESS 1.6 |
| KA2 (sf 0.6, muP 4.4, gq 0.8) | PASS: sf 0.74 +- 0.27, muP 3.9 +- 1.4, gq 0.64 +- 0.45; ESS 2.7 |
| PPC, held-out half (6,481 pairs, 200 posterior draws) | **FAIL**: 9 of 29 beyond 3 sigma |
| Twin DF (sf doubled) | BITES: 20 of 29 beyond 3; worst S3 -12.7 |

The known answers pass only at very low ESS: the bank recovers the truth's neighbourhood, but with a coarse posterior.

**Where the detector model fails (held-out real, predicted, z):**

| observable | real | predicted | z | what it says is missing |
|---|---|---|---|---|
| pair_astro_after_ipd | 0.041 | 0.000 | **+8.2** | Real DR4 lists astrometric binaries (JerkColour and some alternative orbits) that KEEP single-star astrometry at RUWE < 1.4. In the model, listing is a threshold on the same RUWE excess, so every listed mock star fails the RUWE cut first. DR4's NSS detection is not a function of the 5.5-yr RUWE excess alone. |
| astro_G0 (G < 12.5) | 0.176 | 0.061 | **+6.1** | DR4 lists far more bright stars than the model can make. The model's detection does not climb toward bright G as DR4's does. |
| miss_G0 (replacement, G < 12.5) | 0.132 | 0.049 | **+5.7** | The same bright-star listing, through the data-model replacement (orbit and multiple-orbit solutions null the RUWE) |
| R75 (ridge >= 0.75 mag) | 0.100 | 0.053 | +4.4 | Twice as many strongly lifted systems as the population makes: near-twin companions, or a ridge that is not Gaussian (age and metallicity) |
| t2.5_G0 / t2.5_G1 | 0.029 / 0.044 | 0.011 / 0.019 | +4.1 / +3.8 | The RUWE response's tail is too short (the fit's gain already sits at its wall) |
| S3 / S5 | 0.092 / 0.061 | 0.132 / 0.086 | -4.0 / -3.7 | The companion-rich fit makes about 40 % more DR3-to-DR4 motion changes than DR4 shows. This echoes DR4TS1's count: 615 modelled against 240 observed. |
| t1.15_G0 | 0.069 | 0.101 | -3.5 | The RUWE response is too broad at the low end for bright stars |
| pair_miss | 0.156 | 0.107 | +2.9 | (within 3) |

All other shares are within 2 sigma: the ipd shares, RUWE >= 1.4 by G, the faint-star listing, and R35.

**In one sentence:** with the record's orbit-to-RUWE response and a single listing threshold, no population matches DR4's
bright-star NSS listings, its low-RUWE listed binaries, its RUWE >= 2.5 tail, its upper ridge and its motion-change counts
at the same time. The first two need DR4's NSS detection function, not a threshold on RUWE.

## 4. What stage 3 would have reported (not run)

No predicted gamma-hat exists. There is therefore no residual, no bracket reading, no secondary patterns and no boost twin.
The registered label stays UNDECIDED.

## 5. Both readings at equal strength (velocity-free information only)

**Companions could still account for the registered reading.**
- Nothing here limits companions. The model fails, so no population is excluded.
- The fit pulled toward many companions (sf about 1.8), and DR4 lists more bright binaries than the model can produce.
- The velocity-relevant range W_U (log P 4.5-6.0 d, low q) is seen by no calibrated observable.
- The ipd rule that would see it was switched mostly off by the fit.

What cuts against this reading: this is a misfitting model's preference, not a measurement.

**A residual could remain.**
- The motion change S, which is the observable closest to a velocity kick, is the one the companion-rich fit OVER-predicts
  (0.132 against 0.092).
- So the population that the RUWE and listing shares pull toward makes more DR3-to-DR4 motion changes than DR4 shows, as
  DR4TS1 also found.

What cuts against this reading: the same model fails elsewhere, so its S prediction is not a reliable bound either.

Neither reading is a velocity result.

## 6. What would shrink this (needs the owner's GO; nothing fetched)

1. **NSS orbital and acceleration columns** for the 26,262 candidate components: period, eccentricity, Thiele-Innes / mass
   function, significance and solution type for nss_two_body_orbit, nss_acceleration_astro and nss_multiple_orbits. With
   these, DR4's detection function in (P, q, G) replaces the threshold model, and the bright-star and low-RUWE listings
   become inputs instead of misfits.
2. **all_source_astrometry `ruwe`** (the single-star RUWE kept for replaced stars) and gaia_source
   `astrometric_params_solved` / astrometry origin. These turn the 13 % bright-star replacement share into RUWE values and
   separate crowded-field and two-parameter replacements from binaries.
3. **A 250 pc field control** matched in G and colour, with the same NSS columns, for DR4's detection efficiency.
4. **ipd_frac_odd_win and ipd_gof_harmonic_amplitude / phase**, to calibrate the 0.15-1.2 arcsec response. This is what
   would constrain W_U's velocity-relevant cells.
5. **Epoch astrometry and epoch RV** for a calibration subset. These would set the RUWE-response tail directly.

## 7. Limits

- Everything is POST HOC and information only.
- The stage-1 fit is blind to pair velocities by construction (audit PASS).
- The detector inherits DR4RW1's stated failures and H4's orbit-to-RUWE response.
- A population is constrained only where an observable sees it.
- The posterior's ESS is 7, and the known answers passed at ESS 2-3.
- The fit's numbers are a misfitting model's, not a measured population.

## 8. Departures, compute, files

- **Departures.**
  - D1 (two detector nuisances, committed alone before any bank mock).
  - Recorded in commit messages, with no frozen definition changed:
    - the round-2 proposal covariance was nearly rank one, so its density is evaluated with allow_singular;
    - the weighted correlation is computed through np.cov.
- **Compute.**
  - Bank: 2 processes; round 1 36 min, round 2 22 min, round 3 24 min. Peak resident 0.8-1.4 GB per process.
  - Post 109 s (1.84 GB); checks 204 s (1.64 GB).
  - memory_pressure 93-94 % free throughout; swap steady at 4.9-5.2 GB; free disk 163 GB.
  - work/ 8 MB. No network.
- **Files.**
  - Records: `INVENTORY.md`, `FROZEN_CRITERIA.md`, `DEPARTURES.md`.
  - Stage 1 and stage 2: `tia2v_lib.py`, `tia2v_inventory.py` (+ .out / .json), `tia2v_audit.py` (+ .out, `_twin.out`),
    `tia2v_bank.py`, `tia2v_post.py` (+ .out / .json), `tia2v_posterior_draws.json`, `tia2v_checks.py` (+ .out / .json).
  - Stage 3, never run: `tia2g_base.py`, `tia2g_blind.py`, `tia2g_compare.py`, `make_pipeline_copy.sh`.
  - This file.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
