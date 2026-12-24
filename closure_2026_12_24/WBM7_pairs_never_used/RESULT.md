# WBM7: wide pairs never used before

**Verdict: NO WORD, information only.** The new pairs failed the frozen check in strong pull (K5): there, where Newton and the law nearly agree, the new faint pairs already move 9% faster than Newton's skies (1.091 +- 0.005, line 1.05). Without that failure the frozen reading would say CANNOT TELL. The shares below agree with WBM3's, but they may not vote.

The registered label for wide pairs stays UNDECIDED. Form B predicts Newton here, so neither outcome is a win for it.

## The new set

27,316 pairs (2 to 30 kAU), of which 3,747 are below a0 on the canonical footing and 4,433 on the alternative one. No star is shared with the 20,472 pairs used so far, and each star is in one pair only. About 4 pairs are expected to be chance pairs. They come from groups our cuts had left out: faint stars (G 17 to 19), 500 to 550 pc, 10 to 15 degrees from the plane, distances more than 8 pc apart, and larger speed errors. The rule was an expected error of the scaled speed below 0.20, which does not look at the speed.

## The reading (0 = Newton, 1 = the law; the footings are never pooled)

| | canonical, 9.3603e-11 | alternative, 1.1303e-10 |
|---|---|---|
| **Frozen reading**, 27,316 pairs | 0.13 +- 0.34 | 0.14 +- 0.23 |
| its statistical part | 0.17 | 0.14 |
| range over its 18 other voting rows | -0.19 to 0.32 | -0.13 to 0.31 |
| **Second reading** (Addendum A), 15,125 pairs | 0.16 +- 0.36 | 0.10 +- 0.26 |
| its statistical part | 0.22 | 0.19 |
| range over its 18 other voting rows | -0.19 to 0.43 | -0.22 to 0.30 |
| WBM3, the old pairs | 0.13 +- 0.25 | 0.14 +- 0.21 |

The second reading leaves out stars too red for their brightness and takes off the leftover excess, measured on the strong-pull pairs. It was written after K5 failed and before any weak-pull speed was read. It is a repair, not a second test, and it uses a subset of the same pairs. It would read LEANS NEWTON, FRAGILE (nine rows change the word), but it fails checks too.

## Checks

| check | frozen | second |
|---|---|---|
| K1 same engine as before | pass | pass |
| K2 planted orbit shapes come back | pass | **FAIL**, narrowly (0.046 off, line 0.036) |
| K3 planted boosts come back | pass | pass |
| K4 the two laws can be told apart | pass (2.9 / 4.1 errors) | pass (2.6 / 3.6) |
| K5 strong-pull pairs follow Newton | **FAIL** (1.091) | level passes (1.032 +- 0.007), **trend with error FAILS** |

## What was learned

- **Why K5 failed.** The excess sits in stars too red for their brightness: 1.03 in the bluest fifth, 1.25 in the reddest. That is a sign of hidden companions, not proof. Larger measuring errors do not mend it. The old close pairs show 5 to 6% at G 16 to 17, so WBM2 and WBM3 may carry some of it.
- **Orbit sizes agree with WBM3** from separate pairs: 1.51 +- 0.06, 1.83 +- 0.08, 2.27 +- 0.22 against 1.50, 1.78, 2.13.
- **Orbit shapes do not settle.** All new pairs give 1.33, 1.31, 1.14, 0.82, strained against WBM2's (chi2 10.2 for 4). The cleaner stars give 1.49, 1.36, 1.23, 0.77 and agree with WBM2 (3.2 for 4). Both turn rounder outward.

## A check with own code (`wbm7_second.py`, by the checker, no vote)

No star of the new set is in an earlier wide or close pair, and each is in one pair only. Against plain Newton orbits with noise but no hidden stars the new close pairs are 1.12 to 1.14 times too fast, the old close ones 1.03 to 1.04. By fifths of redness the new ones read 1.03, 1.05, 1.06, 1.15 and 1.33. So the reason for the failed check stands: red stars at a given brightness go with fast pairs.

## What could still fool it

- Hidden stars: their share and speeds are assumed, and this set has more of them than the old one.
- The repair matters: without its last step the second reading gives 0.41 and 0.30.
- Shapes: published ones raise the shares to between 0.27 and 0.36.
- Not fully separate from WBM3: same telescope, distance zero point, mass relation, engine and hidden-star model. The errors above include those shared parts, so the two results must not be combined as if independent.

## What a download would give (nothing was downloaded)

ESA archive, table `gaiadr4.gaia_source`, 550 to 800 pc:

    SELECT source_id, ra, dec, parallax, parallax_error, pmra, pmdec,
           pmra_error, pmdec_error, pmra_pmdec_corr, parallax_pmra_corr,
           parallax_pmdec_corr, phot_g_mean_mag, bp_rp, ruwe,
           ipd_frac_multi_peak, radial_velocity, radial_velocity_error
    FROM gaiadr4.gaia_source
    WHERE parallax > 1.25 AND parallax <= 1.8182
      AND parallax_over_error > 20 AND phot_g_mean_mag < 19
      AND ABS(b) > 10

Rough estimates, extrapolated from the local tables: 7.5 million rows, 0.75 GB, 2,200 more pairs below a0 (alternative), statistical error on the share about 0.2. They would be faint, so the K5 trouble would come with them. Within 10 degrees of the plane there is little to gain: dust leaves a few hundred pairs at most.

**More pairs of this kind will not decide it. Knowing which stars are double would.**

Left out as unusable: white dwarfs, giants, the faintest dwarfs and dusty fields (masses), known doubles and bad images (hidden stars), 30 to 60 kAU (chance pairs, tides). Counts for every group are in `wbm7_inventory.out`; rows are in `wbm7.out` and `wbm7_blue.out`; changes are in `DEPARTURES.md`.

Information only; adopts nothing; no gate word moves; kappa = 1/2 and 5.41 are FITTED.
