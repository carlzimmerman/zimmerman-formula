# FHS2 FROZEN CRITERIA: the far halo stars again, with DESI's RR Lyrae and a cleaned list

Written 2026-12-22, committed alone, before any speed in DESI's RR Lyrae list was read and before any script of this lane exists in the
repository. Counting scripts were run first. They read positions, distances, metallicities, labels, scores, signal to noise and the WIDTHS
of the speed errors (differences of percentiles), never a speed. TEST lane. INFORMATION ONLY: adopts nothing, moves no gate word.
kappa = 1/2, 5.41 and L* are FITTED. The footings (canonical a0 = 9.36e-11, alt 1.13e-10 m/s^2) are never pooled.

## 1. Question

FHS1 (closure_2026_12_22) asked whether the halo stars at 80 to 120 kpc move as fast as form B's pull requires. By its frozen rules both footings
pass; after the result five of its Keck stars turned out to be in no RR Lyrae catalogue, and without them both would lean cold. That cleaning was
done with the answer in view. FHS2 fixes the cleaning as a rule, adds DESI's RR Lyrae with radial speeds (arXiv:2504.02924, Zenodo 21231356,
10.5281/zenodo.21231356, data_DESI-2024-0499.zip, sha256 899f24e6...a85907), and grades again.

**This is an update, not an independent test.** Most of the stars were already used. New and unseen: the speeds of 20 DESI stars, their sideways motions,
and the sideways motions of the confirmed Keck stars as part of a fit.

## 2. Known before freezing

All of FHS1, its after-the-result section and its blind repeat: f (speed of the stars / speed the model needs) canonical 0.882 +- 0.101, alt 0.852 +- 0.098 by the
frozen rules; 0.783 and 0.756 without the unconfirmed Keck stars; 0.812 and 0.783 with the two too-fast stars out as well and the K giants' DR4 motions in;
DESI's halo (H) 0.901, 0.796, 0.821 in the same three cases. North 0.64, south 1.00 without the unconfirmed stars (canonical).
From DESI's paper: speeds corrected for pulsation, error typically 7 to 11 km/s, 58 per cent of the stars seen once; an outlier part in their model; a common
offset of +0.93 km/s; anisotropy 0.39 +- 0.06 for the metal-poor halo; nothing about the spread of the speeds beyond 80 kpc.
Counts of this lane: 82 field stars beyond 80 kpc by the paper's distances; 65 at 80 to 120 kpc by the distances of section 3; 28 of them off the Sagittarius band;
20 also away from known satellites (19 north, 1 south). Three of those 20 are Keck stars of FHS1.
**Expectation:** about 0.8 on both footings, with an error near 0.09, so LEANS COLD or a PASS close to the line. Whatever it is, the star-count slope (0.07) stays the largest error.

## 3. What changes against FHS1 (everything else, sections 4 to 6 of its criteria, is kept word for word)

1. **DESI's list, `DR`:** rows with an empty system name. Speed v0_50, error (v0_84 - v0_16) / 2, heliocentric.
   Distance: PS1's modulus where PS1 has the star within 1 arcsec with score S3ab > 0.9; otherwise 5 log10(100 dh) + 0.33 [Fe/H] + 1.05 - 0.485. That is their own
   dereddened magnitude with one fixed absolute magnitude, 0.485 on PS1's scale. Reason, found from distances alone: beyond 60 kpc their distances scatter
   by 0.20 mag around PS1's and lie 0.08 mag high, because the metallicities of faint stars are noisy; with one absolute magnitude the scatter is 0.07 mag.
2. **The Keck list** keeps only stars that are in PS1's full RR Lyrae table (any score) or in Gaia DR4's RRab list, within 2 arcsec.
3. **Too fast to be there:** a radial-velocity star leaves if its sideways speed at the listed distance is above 533 km/s (the largest model escape speed at 85 kpc) by more than 3 errors.
4. **Every radial-velocity star uses its Gaia DR4 motion** (gaiadr4.gaia_source within 0.0005 deg of the listed position, ruwe < 1.4, all pieces finite), with the 5 per cent
   distance error and the scale chi as before. No match: radial speed only.
5. **One entry per star.** Order of the lists: BHB, KG, DR, RL. A star with a radial velocity is taken out of the proper-motion list `PM`.
6. New mocks at the new real positions (200 at f = 1; 100 each at 0.75, 0.85, 1.15, 1.25) give the bias factor, the scatter and the power, by FHS1's rules.
7. Variants: FHS1's v1 to v8 and v10 to v13; v9 without any RR Lyrae radial velocity (DR and RL); v14 without DR; v15 DR stars with a PS1 score (S3ab or S3c) above 0.9 only; v16 DR stars with v0_std
   > 25 km/s out; v17 RL before DR for stars in both; v18 the paper's own distances for DR; v19 radial speeds only, no DR4 motion for any radial-velocity star (FHS1's treatment, BHB excepted).
8. CONTESTED: as FHS1.

## 4. Words

The same words with the same numbers: PASSES |z| <= 2, LEANS 2 to 3, FAILS beyond 3, NO VERDICT if sigma_f > 0.15 or a known answer fails; FRAGILE and CONTESTED as before; each footing by itself.
**Halves:** north (b > 0) and south are fitted alone, each with its own mean motion, bias factor of the full sample, own sigma_f, and get the same words, printed as second-rank words.
SPLIT is added to the headline if the two halves differ by more than 2 times their joint statistical error.
Comparators H and N: printed, not graded. **Reading rule:** if H gets the same word as form B, the result says nothing for or against form B relative to an ordinary halo, and must be told that way.

## 5. Known answers, before the stars are graded

- KA1: with FHS1's lists and switches this program returns FHS1's raw f for both footings to 0.002.
- KA2: Draco's RR Lyrae in DESI's list (system name draco_1): weighted mean of the speeds within 3 km/s of -291, and their distances by rule 1 between 74 and 82 kpc (median).
- KA3: stars in both DESI's and the Keck list, any distance: mean difference within 3 of its own errors; and the same for stars in both DESI's RR Lyrae and DESI's BHB list
  (pulsation can move single BHB readings by up to 60 km/s: printed, not graded).
- KA4: the mocks: mean f within 5 per cent of 1, and the 68 per cent interval holds the truth in 55 to 80 per cent.
Mutations: M1 the Sun's motion flipped in the proper motions; M2 the two proper-motion components swapped; M4 the sign of DESI's RR Lyrae speeds flipped (heliocentric): each must move f by more than its error
or, for M4, raise the misfit (ln L down by more than 5). M3 is printed only.

## 6. Order

This file alone; scripts, KA1, KA2, KA3 and mocks; the stars once; mutations; the blind repeat (an agent with this file and the data but no number of this run; it may be shared with the
synthesis lane that follows). Departures go into DEPARTURES.md. Named limits: FHS1's, and only one DESI star in the south, so the new speeds speak about the north.
