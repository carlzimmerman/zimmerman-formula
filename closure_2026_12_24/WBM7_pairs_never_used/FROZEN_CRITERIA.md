# WBM7: wide pairs that no reading of ours has used

2026-12-24. Information only: adopts nothing, moves no gate word; the registered label stays UNDECIDED. kappa = 1/2, 5.41 and L* are
FITTED. Footings are never pooled. No speed and no direction of motion of the new pairs was computed or looked at before this file.

## Question

Every reading so far rests on the same 20,472 pairs. What do other pairs say, with none in common and no star in common? Newton is 0, "the law" 1,
in units of the law's boost. WBM3 found 0.13 +- 0.25 (canonical) and 0.14 +- 0.21 (alt).

## Pairs, chosen from the inventory (`wbm7_inventory.out`)

Source: the pair finder's list for the larger star table (parallax above 1.75 mas, more than 10 degrees from the plane). Kept if all hold:

- 2 to 30 thousand au; mean distance below 550 pc; parallax over error 20 or more for both; A_V below 0.5 for both; |b| above 10 degrees.
- RUWE below 1.4, ipd_frac_multi_peak at most 2, radial speeds agree (old rule), in none of Gaia's lists of double stars (old rule), not flagged as unrelated.
- No white dwarf (MG above 3.25 colour + 9.625), no giant (MG below 4 and colour above 0.95), both MG below 11.1 (where the mass relation ends), total mass below 4.31.
- Parallaxes agree to 4 errors. The old extra limit of 8 pc is NOT made.
- If neither star has a radial speed: 40 km/s times the angle between the stars is below 0.1 of the circular speed.
- Expected error of the scaled speed in one direction, from Gaia's errors, separation and masses only, below 0.20. This replaces the old last cut and does not know the measured speed.
- Not one of the pairs of `U_main`, `R_main` or the registered lists. A pair that passes all old cuts except the last is taken only if that expected error is 0.10 or more (nearer to the line the old cut also depended on the speed).

27,316 pairs, 3,747 below a0 canonical, 4,433 alt (old: 2,889 and 3,450). About 4 of these 4,433 are unrelated stars (30 shifted skies), so they are neglected. **One sample.** What is new in it: 17 < G < 19 (most), errors above the old line, distances apart by more than 8 pc,
10 to 15 degrees from the plane, 500 to 550 pc.

**Strong pull:** new pairs at 0.5 to 2 thousand au, at least 2 arcsec apart, same cuts, none of WBJ6's close pairs.

**Not used, and why:** white dwarfs and giants (masses wrong), MG above 11.1 (masses wrong), RUWE and double-star lists (hidden stars), dust (masses wrong), 30 to 60 thousand au (our orbits stop at 60, tides, 1.7 per cent unrelated), pairs flagged as
unrelated, triples and clusters.

## Method (WBM2's, on this sample)

1. Pairs: parallax offset star by star from the 8 most alike near stars; motions as vectors in space; distances, masses, speeds again (`wbm2_data.pairs`).
2. **Gaia's errors** are too small: parallax differences of pairs closer than 8 thousand au are 1.08 times as wide as quoted, at all magnitudes 14 to 18.5. The skies carry all errors times 1.08; +-0.05 of that factor is a systematic error.
3. Orbit sizes: WBM3's fit to the counts of the new pairs with G above 17, without the cut on the error of the speed, unrelated pairs from the shifted skies.
4. Orbit shapes: from the directions of the new pairs only (wide and close), corners as in WBM2. Compared with WBM2's.
5. Skies: WBM2's engine with these cuts, hidden stars in 0.179, 64 per case; value: the frozen pipeline's gamma, 32 (real) and 4 (skies) seeds.
6. Share = (value - Newton's sky) / (law's sky - Newton's sky). Its error: scatter of the skies (with the errors of the shapes), the registered systematic errors of the NEAR sample (0.0412 / 0.0300; larger than the far ones), the error of item 2.

**Forecast** from the counts and WBM2's scatter: statistical error of the share 0.18 canonical, 0.13 alt; with systematic errors about 0.32 and 0.22, so the two laws lie 3.1 and 4.5 errors apart. The skies decide (K4).

## Words

WBM1's: FAVOURS NEWTON / FAVOURS THE BOOST (within 2 errors of one, 3 or more from the other, both footings), LEANS (2 instead of 3), CANNOT TELL (else), FRAGILE if a voting row gives another word.
Agreement with WBM3: shares differ by less than 2 errors, errors without the shared systematic ones. The two are not combined here.

**Voting rows, 17:** WBM2's shapes; published shapes; no hidden stars; in 0.373; slow ones only (0.25); orbit sizes one error steeper; WBM3's sizes; second mass relation; masses put right with the strong-pull pairs (a straight line of ln speed in ln mass);
errors times 1.00; times 1.16; expected error below 0.15; G above 17 only; G below 17 only; |b| above 15 only; systematic errors doubled; boosted sky lowered by 0.028.
**Shown, no vote:** no parallax offset; motions as the builder made them; one shape (1.35).

## Checks, in this order

- K1: this lane's builder gives back WBM2's columns for the old pairs (separation, speed, direction, masses to 1e-6).
- K2: planted corners (1.5, 1.4, 1.1, 1.0) come back within 2 errors of the mean of 24 skies, or within 0.03.
- K3: made-up Newton and made-up boosted pairs through the whole chain: mean distance from the truth below 0.5 errors.
- K4: the laws lie at least 2 errors apart. If not: information only, no word.
- K5: strong pull. Middle speed of the real close pairs over Newton's sky within 5 per cent of 1. By thirds of the expected error, and of mass: printed; the top and bottom third of the expected error must agree to 3 per cent or 2 errors. If K5 fails: no word.

K5 is read before the weak-pull pairs. Then the real pairs are read once.

## Known limits

The same telescope, zero point, mass relation, orbit engine and hidden-star population as before: separate pairs, not separate systematic errors. Fainter stars: RUWE sees fewer hidden stars. Third stars fainter than Gaia's parallax limit are not searched for. RAW2 (9 December) let parallaxes over error of 20 into
one side row under 250 pc, and other lanes read part of the old candidates with other random seeds, so a few of these pairs were touched before, never as a sample of their own.

Guess: share 0.2; Newton within 2 errors, the law at 2 to 4; FRAGILE by the published shapes.
