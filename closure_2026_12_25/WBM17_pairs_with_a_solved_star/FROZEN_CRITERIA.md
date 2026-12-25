# WBM17 rules, fixed before any speed is read: wide pairs in which Gaia has solved the hidden star. Newton or the law's boost?

2026-12-25. **Information only: adopts nothing, moves no gate word; the registered label stays UNDECIDED.** kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled. "The law" is the form without form B's screening. **Form B predicts Newton for wide pairs, so Newton is no win for it, and a boost would count mildly against it.**

## Why

Every reading so far (WBM2 to WBM14) used the same pairs: 20,472, of them 2,881 with a pull below a0. The two ways of reading them disagree, and hidden stars are the standing doubt. More readings of those pairs are no new evidence.
**These pairs were never read.** One of their stars has a companion whose orbit Gaia DR4 has solved; for that reason they were cut from every list before. For such a star the main table gives the motion of the centre of the two stars, so the companion no longer disturbs the speed. A paper of December 2026 lists some such pairs (arXiv:2612.21015) and only counts them; no gravity test with them was found.

## The pairs (`wbm17_pairs.out`, `wbm17_counts.out`: positions, brightness, errors and orbital periods only)

Pair finder, dust, sky, distance and image cuts as in WBM8: |b| > 15 degrees, parallax known to 1 in 40, at most 2 two-peaked, distances agreeing, chance below 0.01, dust below 0.5. New:
- **Solved star:** (1) type Orbital or AstroSpectroSB1 taken over by the main table (no RUWE given there), any period; or (2) all its orbits shorter than 100 days and RUWE below 1.4: that wobble averages out in 5.5 years. Not if Gaia also lists a changed motion, two orbits or a drift in speed.
- **Other star:** as clean as always (RUWE below 1.4, on none of Gaia's lists), or itself solved.
- Both stars to G 18.5 (before: 17). Separation 2 to 30 thousand au. Error of the speed below 0.15 of the circular speed (before: 0.10, with the speed itself in the cut; here the cut knows no speed).
- Masses from light; a solved star counts 1.35 times. That number only sets the scale, and the strong pairs hold the scale.

**4,597 pairs, none read before; 750 with a pull below a0 (canonical), 355 near (under 250 pc) and 395 far.** Weak and strong pairs are alike in distance, mass, brightness and period.

**Known beforehand:** distances. The two parallaxes of a pair agree within their errors at every orbital period (scatter 0.84 to 1.13 of the stated errors for kind 1; 1.0 to 1.4 for kind 2). Orbits that the main table did not take over failed this test (1.6 to 3.3) and are left out. **Not known:** any speed or direction. The finder's own cut (speed under that of a bound pair of 5 suns, plus 2 errors) has used them; nothing was printed. The real motions lie in a separate file that only the reading program opens.

## The reading

x = speed over the circular speed of Newton. Made-up skies: WBM8's engine unchanged, on these pairs, with WBM8's measured orbit shapes and sizes, a hidden star in a share h of the pairs, 5 per cent of scatter in all masses and 12 in those of solved stars.
**Fit (main):** the whole spread of ln x in seven steps of pull (0.35, 0.7, 1.2, 2, 4, 10 a0), against made-up spreads for boosts of -1, 0, 1 and 2 times the law's. Free: **beta (0 Newton, 1 the law)**, one scale for all pairs, and h.
**Second way:** the registered gamma, unchanged, on the same pairs, turned into a share of the boost by the same skies.
Errors: 100 made-up skies each for Newton and for the law, orbit shapes drawn anew within WBM8's errors each time; half the span that holds 68 of 100. Added in quadrature: 0.10 for all else.

## Known answers (done, `wbm17_fit_power.out`)

| made-up truth | canonical beta | alt beta | one reading's error |
|---|---|---|---|
| Newton | 0.07 +- 0.05 | 0.00 +- 0.05 | 0.25 / 0.28 |
| the law | 0.97 +- 0.07 | 1.09 +- 0.07 | 0.40 / 0.40 |

Hidden stars in 0 or 0.187 of the pairs, masses of solved stars 15 per cent higher or scattered by 25, and errors of their motion 1.4 times larger move beta by 0.04 at most. If the true orbit shapes are the published ones, Newton reads -0.13 and the law only 0.54.

## Gates

- **G1:** distances agree. PASS, known.
- **G2:** the fit describes the pairs: minus ln likelihood at the best fit not above that of 99 of 100 made-up skies, near, far and together. If it fails: NO FIT, no word.
- **G3:** directions: the mean of cos 2 psi in WBM8's bins of separation against its shapes: chance above 0.01. If it fails, shapes fitted to these pairs replace WBM8's, and the word can be LEANS at most.
- **G4:** strong pairs (above 4 a0) with a small and with a large error over the circular speed (split at the middle): ln of their middle x differs from the skies' difference by less than 2.5 errors. This is where WBM10 found trouble. If it fails, the word is CANNOT TELL.

## Words

On each footing: distance from Newton (beta against the Newton skies' mean and error) and from the law (the same with the law's skies).
**FAVOURS NEWTON / FAVOURS THE BOOST:** on both footings within 2 errors of that one and 3 or more from the other. **LEANS** to one: the same with 2. **NEITHER:** 3 or more from both on both. Else **CANNOT TELL.**
The second way must agree: if its share differs from beta by more than 2 errors of the difference (from the same skies), the word is CANNOT TELL.
**What the word can do:** a LEANS or FAVOURS here is one new vote of about 3 to 4 errors at best. It changes no label.

## Rows (FRAGILE if one changes the word)

1 near alone; 2 far alone; 3 periods under 1,500 days; 4 error below 0.10; 5 both stars to G 17; 6 only kind 1; 7 published orbit shapes; 8 orbit sizes all a^-1.6; 9 errors of the solved stars' motion 1.4 times larger; 10 strong pairs weighted to look like the weak ones in distance, brightness and period; 11 close pairs (0.3 to 2 thousand au) added to hold the scale. In rows 1 to 6 the errors grow, so only a change to the other side or a loss of the word against its own forecast is told apart: each row prints both.

## Shown, no vote

- beta of the same fit on the ordinary pairs of WBM8, read before. They stay what they are; this only shows whether the new program gives the old answer (0.03 to 0.14).
- The old value and the new one together, the shared error of the orbit shapes counted once.
- The share h of pairs with a further star. Beta for short-orbit stars alone. Pairs with both stars solved.

## What could still fool it

- Orbit shapes: taken from ordinary pairs. Triple stars may have other ones. G3 sees only a large difference with 750 weak pairs.
- A third close companion of a solved star, or a hidden one of its partner: solved pairs are known to have more of them. h is free, but its kind is the record's.
- A wrong orbit gives a wrong centre motion. Distances would show it; for periods beyond 5.5 years motion and orbit are hard to part, and only row 3 tests that.
- The mass of the solved companion is not used star by star. If it depended on the separation, the scale would shift; no reason is known.

## Order

This file alone. The programs for pairs, skies and power exist already (they are where the numbers above come from) and are committed next, with the reading program. Then one reading. A second program is written blind from this file, with its own pairs, masses, skies and fit; the lane's word is joint only if both give it.

## Guess

beta 0.3 +- 0.3, CANNOT TELL or LEANS NEWTON; h about 0.12; G4 the gate most in danger.
