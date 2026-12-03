# DR4TGT1 result: a companion-screening target list for clean, bright Gaia DR4 wide binaries

**Planning product, information only.** No registered word changes (the DR4 wide-binary labels and DR4CS1's word stay UNDECIDED
on both footings). Nothing is adopted. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. No sentence
here says data confirm, support, rule out or close anything. No network, no new data. Selection and ranking used non-velocity
columns only (key guard asserted; twin TWv).
Criteria `FROZEN_CRITERIA.md` committed alone first (16635763d8); code and outputs 72386b4935; departure D-TGT1-01.

## 1. The clean, bright pool (`tgt1_pool.out`)

| pool | U close | U wide | V close | V wide | total |
|---|---|---|---|---|---|
| fainter G <= 12 | 283 | 185 | 23 | 97 | 588 |
| **fainter G <= 13 (the list)** | **414 (N 208 / S 206)** | **341 (170 / 171)** | **63 (27 / 36)** | **249 (115 / 134)** | **1,067** |
| fainter G <= 14 | 602 | 584 | 149 | 838 | 2,173 |
| G <= 13, both RUWE < 1.2 (information) | 1,078 | 739 | 206 | 703 | 2,726 |

Close = 0.3-2 kAU, wide = 2-30 kAU. V has no close pair below 1 kAU at > 4 arcsec. The 12-bin counts are in `tgt1_pool.out`.

## 2. Leverage: minimum number of screened pairs for 3 sigma (`tgt1_leverage.out`, mock skies only)

DR4CP1's conditioned skies, 100 per hypothesis per sample; coarse two-bin r_b; per-pair standard deviation of r_b about 0.6-0.75
in either bin. On the whole G <= 13 pool the rise has sigma 0.052 (U), 0.090 (V), **0.045 combined**, against a slight-boost
(TP6) rise of +0.025 / +0.031 in this statistic for these pairs. DR4OF1's companion population leaves only a small rise in this
pool (+0.003 unscreened, -0.000 at e = 0.8), inside S/3 at every efficiency, so the bias condition never binds; the limit is
counting statistics. Removing detected companion pairs slightly raises the N needed.

| pool | screen e | canonical (S = 0.026): N (close / wide) | alt (S = 0.031): N (close / wide) | word |
|---|---|---|---|---|
| G <= 13 | 0 | 28,898 (14,449 / 14,449) | 20,328 (10,164 / 10,164) | not achievable within the pool |
| G <= 13 | 0.50 | 31,262 (15,631 / 15,631) | 21,990 (10,995 / 10,995) | not achievable within the pool |
| G <= 13 | 0.80 | 32,874 (16,437 / 16,437) | 23,124 (11,562 / 11,562) | not achievable within the pool |
| G <= 13 | 0.95 | 33,744 (16,872 / 16,872) | 23,738 (11,869 / 11,869) | not achievable within the pool |
| G <= 12 / G <= 14 / RUWE < 1.2 | 0-0.95 | 29,000-34,000 / 29,000-34,000 / 26,000-44,000 | 20,000-31,000 | not achievable within the pool |

**No achievable N reaches 3 sigma.** The pool holds 477 close and 590 wide pairs; 3 sigma needs about 10,000-17,000 in each bin,
which is more than the whole 0-500 pc rise sample's clean pairs of any brightness (DR4CP1's clean set: 1,065 close, 2,346 wide)
and comparable to all its close pairs (25,843) with no cleanliness cut at all. Screening the whole G <= 13 pool reaches about
0.55 sigma (canonical) / 0.7 sigma (alt) on the rise.

## 3. The list

`DR4TGT1_targets.csv`: all 1,067 pool pairs, ranked by precision gain on the rise per unit observing cost; columns and cost model
in `README_targets.md`. RV cost of the whole list about 2,000 h (3 epochs, PROVISIONAL model), median 98 min per pair.

## 4. What a screen needs per target (from memory, PROVISIONAL, bracketed)

- **Which companions matter.** A companion of mass m at a AU around a 0.8 Msun star moves it by m / (M + m) x 29.8 sqrt((M + m)
  / a) km/s. Adding 0.05-0.1 km/s needs m >~ 4-7 M_Jup at 5 AU, 11-22 M_Jup at 50 AU, 22-45 M_Jup at 200 AU: low-mass stars
  and brown dwarfs, down to giant planets close in.
- **Radial velocities.** 10-20 m/s per epoch (bracket 5-30), 3-4 epochs (bracket 3-6) over at least 2-3 years, on a 2-4 m
  spectrograph at R >~ 40,000; both stars of each pair. Over 3 years the velocity change is about K x 2 pi x 3 yr / P, so such
  companions show as a trend out to roughly 10-20 AU (P <~ 100 yr); near-equal-mass inner binaries also show as double lines.
- **Imaging.** 5-200 AU is 0.01-4 arcsec at 50-500 pc (for the list's median distance, about 0.03-1.5 arcsec). Inner working
  angle <= 0.1 arcsec (bracket 0.05-0.2) needs adaptive optics on a 3-10 m telescope or speckle on a 4 m; contrast DeltaK >~ 5
  at 0.2 arcsec and 8-10 at 1 arcsec (bracket 5-12) for 0.02-0.1 Msun companions of Gyr-old K / G dwarfs. Brown dwarfs near the
  0.05 km/s threshold at 100-200 AU are at the hard end. About 10 min per star.
- **The gap.** Companions at about 15-30 AU around the 250-500 pc pairs (0.03-0.1 arcsec, P ~ 60-160 yr) are reached well by
  neither; Gaia DR4 epoch astrometry (DR4EA1's screen) is the natural third leg.
- **Total time, order of magnitude.** The minimum N (about 3 x 10^4 pairs, mostly fainter than the spectrograph limit) would take
  about 5 x 10^4 to 10^5 h of RV time plus about 10^4 h of imaging: not feasible. The whole list: about 2,000 h RV + about 360 h
  imaging (about 250 + 45 nights).

## 5. Twins (`tgt1_list.out`)

- **TWk** (key guard raises on `v_perp_kms`, directly and through the CSV reader): **PASS**.
- **TWv** (inputs with `v_perp_kms`, `n_rv` deleted and stage_A cut to the 7 allowed columns): byte-identical list
  (sha256 0b0b1b9f17e99776...): **PASS**. No velocity was used.
- **TWg** (planted magnitudes): the rank-1 pair left the list and the planted pair entered (rank 586), but the other S rows are not
  in the same relative order: **FAIL as frozen** (D-TGT1-01: the greedy re-interleaves queues). Information: the row set changes
  by exactly the two planted pairs and the order inside every queue is unchanged.

## 6. In plain words

The clean, bright wide binaries already in hand, bright enough for a 2-4 m spectrograph, number about a thousand (1,067 at
G <= 13; 2,173 at G <= 14), split about evenly between the northern and southern sky. Screening all of them for hidden
companions would cost about 2,000 hours of radial-velocity time plus a few hundred hours of imaging, and the list is ranked so the
cheapest, most useful pairs come first. But even a perfect screen of every one of them would measure the rise of the excess with
separation to only about +-0.045, against a slight-boost-size rise of about 0.03: reaching 3 sigma needs some 20,000-34,000
screened clean pairs, twenty to thirty times what exists, whatever the screen's efficiency. So a screening campaign cannot by
itself decide the rise question. What it can do is measure, directly, how often clean, bright pairs carry hidden companions and
how much those companions add; the mock companion model used in DR4CP1 assumes this, and the data's contamination ladder is about
three times steeper than that model gives.

## 7. Caveats and PROVISIONAL assumptions

- PROVISIONAL: G_lim 13 (bracket 12-14); RV precision 10-20 m/s (5-30), 3-4 epochs (3-6), 2-3 yr span; imaging IWA 0.1 arcsec
  (0.05-0.2), contrast DeltaK 5-10 (5-12); cost model (15 min at G = 12 per star per epoch, 5 min overhead, 3 epochs, airmass at
  transit, sites at +28.8 / -29.3 deg); 10 min imaging per star; the reflex-velocity threshold uses M = 0.8 Msun.
- The leverage uses DR4OF1's companion population (RUWE-linked, 0.100 km/s per axis, mu 0.26) and a perfect "remove if detected"
  screen; a population that tracks faintness or a screen that misses wide-orbit brown dwarfs is not mocked. Statistical errors
  only; the data's errors were about 1.2 times the mock spread in DR4CP1.
- The coarse two-bin statistic is not DR4CP1's ladder; its TP6-size rise for these pairs (+0.025 / +0.031) matches the frozen S.
- Sample V's catalogue is DR4UX1's `ux1_sample_V.csv`, kept by DR4UX1 in session scratch only; this lane read that copy after
  checking its sha256 against `DR4UX1_union_rise_with_separation/ux1_build.json` (f1e214a6...). To rebuild it, run DR4UX1's
  `ux1_build.py` (writes `ux1_sample_V.csv` into its scratch directory) and check the hash.
