# WBJ2 frozen criteria: why do the near and far halves of the far wide-pair sample disagree?

Written 2026-12-23, committed alone, before any program of this lane. **Information only: adopts nothing, moves no gate word, changes no word of WBJ1, DR4CS1 or DR4NF1.** kappa = 1/2, 5.41 and L* are FITTED (kappa_fit below is the pipeline's inner anchor, another quantity). Canonical and alt are never pooled.

## 1. Question

R, 13,111 wide pairs at 250 to 500 pc, reads 1.160 / 1.175 in its near half and 0.980 / 0.985 in its far half (cut at 375 pc), with Gaia's parallax correction in (WBJ1). Against Newton's sky with hidden stars that is a gap of about 3 errors. Is it chance, hidden stars, a fault in the DR4 motions, or none of these?

## 2. Known before

- After the fact by birth: the split was singled out because it looked odd.
- DR4NF1 has shown that the far half is not the worse measured one; that matching errors, brightness or mass does not close the gap; that a shift of all parallaxes does not; and that in slices the value goes up and down with distance and does not simply fall.
- WBJ1's halves and their distance from Newton's sky are known, with kappa_fit 1.005 / 1.003 near and 1.057 / 1.056 far.
- **Not seen:** the gap for any other split of R with this fit; the fit on DR3 motions; skies with unequal shares of hidden stars. Of the DR3 file only the ids were read: 12,939 of 13,111 pairs have both stars.

## 3. Tests, each with its own word, per footing

Skies, fit and catalogue are WBJ1's, with fresh seeds. A gap is the value of one half minus the value of the other; its z is taken against the mean and scatter of the same gap in the skies.

**T1, chance.** R is cut in half in 14 ways: at 375 pc, and at the median of G of the brighter star, G of the fainter, colour of the brighter, total mass, mass ratio, height above the Galactic plane (|b|), direction to the Galactic centre (cos l cos b), declination, |ecliptic latitude|, larger RUWE, larger proper-motion error, sideways speed of the pair, position angle (folded to 0 to 90 degrees). Splits by separation are left out: a half would lack its inner or outer pairs. On 512 Newton skies (share 0.179) the largest |z| of the 14 is found for each sky. p = share of skies in which it is at least the real |z| of the distance split.
CHANCE IS ENOUGH: p at or above 0.05. CHANCE IS STRAINED: 0.01 to 0.05. NOT CHANCE: below 0.01. The p of the distance split alone is printed beside it.
Voting rows (256 skies each; another word makes it FRAGILE): no hidden stars; share 0.373; no parallax correction; boosted sky (lower band edge).

**T2, are the errors too small?** 400 random halvings of the real pairs give the scatter of a gap that means nothing; one random halving of each sky gives the same for the skies. ERRORS TOO SMALL if the ratio is 1.25 or more, else ERRORS FINE.

**T3, hidden stars.** Skies with shares 0, 0.179, 0.373, 0.65 and 1 (128 each) give value and kappa_fit of each half as a function of the share. Fitted: one share for each half between 0 and 1, and one common factor on kappa_fit (masses, shape of orbits); four numbers, three free, one degree of freedom. HIDDEN STARS CAN DO IT: p at or above 0.05. STRAINED: 0.01 to 0.05. CANNOT: below 0.01. Row: the same on the boosted sky.

**T4, DR3.** The same pairs, distances and masses with DR3 proper motions. Expected if the stars really move so: each DR4 motion with extra noise that brings its error up to DR3's (64 draws), all on the pairs that have both. SAME IN DR3: the DR3 gap lies within 2 scatters of that. GONE IN DR3: 3 or more scatters nearer to zero. Else CANNOT TELL. If the expected gap is less than 3 of its scatters from zero, the word is CANNOT TELL. DR4 contains DR3's measurements, so a fault shared by both would pass unseen.

**Shown, no vote:** the ratio of near to far speeds in each bin of acceleration, against the skies; the seven slices of DR4NF1 over both samples and the share of skies as uneven; the gap without pairs whose motion changed by more than 3 errors between DR3 and DR4; WBJ1's joint number with the halves counted as two samples and the errors widened by the square root of chi2 per degree of freedom where that is above 1.

## 4. Checks (a fail of C1 or C2 means no word)

- C1: the halves give 1.1600 / 0.9800 and 1.1750 / 0.9850.
- C2: the halves of the fresh Newton skies agree with WBJ1's skies within 0.015.
- C3, sabotage: speeds in the near half raised by the registered shape with 1.18 and with 1.36. The share of skies that would read NOT CHANCE is printed for both; for 1.36 it must be at least 0.9, or T1 has no word.

## 5. What the words would mean

- CHANCE IS ENOUGH: the split needs no cause, and WBJ1's joint number stands as an average.
- NOT CHANCE with no cause found: R holds something our skies lack, and neither its value nor WBJ1's word should be leaned on.
- HIDDEN STARS CAN DO IT: the split is one more reason to measure their share.
- GONE IN DR3: a fault in DR4's motions of these stars; that would touch every DR4 wide-pair reading.

A gravity boost depends on acceleration, not on distance from us, so no word here speaks for or against one.

## 6. My guess

T1 STRAINED (0.5), ENOUGH (0.35), NOT CHANCE (0.15). T2 fine (0.85). T3 CANNOT (0.85): more hidden stars raise value and kappa_fit together, and here the half with the higher value has the lower kappa_fit. T4 SAME (0.85).
