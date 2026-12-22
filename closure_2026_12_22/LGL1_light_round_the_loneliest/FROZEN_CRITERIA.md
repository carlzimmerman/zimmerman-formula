# LGL1 criteria: does the light bent by the loneliest red galaxies follow one curve of the law, or ordinary halos?

2026-12-22. Written before any tangential shear round these galaxies was printed or read. (The program that makes the sums stores it; no output shows it. This lane makes no git commit itself, so the order rests on file times, on `criteria.sha256` and on the twins, which stand in for the real run.) Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical (a0 9.3603e-11) and alt (1.1312e-10 m/s^2) are graded separately, never pooled. "Cold" always means cold dark energy, never a particle.

## Why
LDR3 asks this with the speeds of small companions. This is an independent leg: other data (KiDS-Legacy shapes), another way of weighing (light bending, no orbits, no companions needed). Light is taken to feel the same pull as matter (f = 1).

## Galaxies (`lgl1_prep.out`, counts only)
LDR3's rule for samples A and B: red, log star mass 10.3 to 11.8 on DESI's one scale, no measured galaxy within 1.0 dex of the star mass inside 1 Mpc and 1500 km/s, none within 1 magnitude there, no unmeasured target within 1 magnitude inside 300 kpc, and at a redshift where a galaxy 1.0 dex lighter would be seen. Here on KiDS-Legacy north and out to redshift 0.30 instead of 0.16. Below 0.16 the list agrees with LDR3's own program for 2,970 of 2,974.

**4,053 lenses:** 663, 1,201, 963, 720, 506 in the steps 10.3-10.6-10.9-11.1-11.3-11.8; median redshift 0.10 to 0.20.

## Already known to me
- LVM1 and MSS1 (nothing within 1 magnitude, log 10.9 to 11.3): their stack holds 1,636 of these lenses. Its signal is known: about 0.7 to 0.8 of what a galaxy holds under the law, wide errors. FSK1 and RGX1 likewise.
- LSI1: round lone DESI galaxies of log star mass below 11.0, all colours, little signal beyond 0.3 Mpc and none beyond 0.5.
- LDR3's page before its reading, and its forecasts. Not its answer.
- **Not known:** the steps 10.3 to 10.9 and 11.3 to 11.8, and the slope.

## The measure
Excess surface density in five steps of star mass and four rings: 60 to 100, 100 to 160, 160 to 250 (LVM1's) and **250 to 400 kpc**. The fourth is added for power, before any reading: it raises the chi-square between law and halos from 13 to 20. These galaxies are alone out to 1 Mpc, and simulated neighbours add less than 0.1 Msun/pc^2 there. The three-ring version is a counted row. A fifth ring, 400 to 630, is shown and not used.
- Sources: KiDS-Legacy, Z_B above z + 0.2; LVM1's calibration factor; 60 random points per lens in the same 40 strips of sky, taken off. The lenses' own source weight divides, as in WGH1 (its A1); FSK1's recipe is a row.
- Errors: the cross shear, lens by lens, widened by 1.12 in the second ring (jackknife). Errors of level and slope: the largest of jackknife, redrawn lenses and noise.
- **Law:** need = held x exp(a + b (log star mass - 11)). Held is LDR3's: weighed stars (at the mean central speed for the star mass) + 0.05 + 0.9 star masses of gas, 2.7 to 3.0 in all. Halo of the law cut at 1 Mpc. One curve means b = 0 and one level between 0.65 (stars alone is 0.69) and 1.05 (stars and gas is 1.0).
- **Ordinary halos:** UniverseMachine, chosen by the same rule with this lane's redshifts, depth and measured share (0.826), star masses matched at 2,650 square degrees. Each host bends light with its own halo (concentration from its own Vmax), its host halo if it is a satellite (0.4 per cent), neighbours within 2 Mpc, and stars of 1.7 star masses. 0 or 0.1 dex more noise in the star masses, whichever fits better.

What they predict, in the law's units: level 1.09 at log star mass 11 and slope +1.53 (0.1 dex: 1.04 and +1.39), canonical. The speeds' halos have level 0.82 and slope +1.82, so a level alone cannot decide; level and slope together can.

## Power (`lgl1_forecast.out`)
Error of ln level at 11: 0.21; of the slope 0.67; of the level with b = 0 held: 0.18. The slope error is below 0.8, so level and slope are judged together.

## Words, per footing
Chi-square over 20 numbers. Common errors: 0.20 on the law's slope (LDR3's), 15 per cent on the halos' level in signal. D = halos less law.
- **ONE CURVE OF THE LAW:** D of 6 or more, p of the law above 0.01.
- **ORDINARY HALOS:** D of -6 or less, p of the halos above 0.01.
- **NEITHER:** both p below 0.01. **CANNOT TELL:** anything else.
- **Second word, only if the first is not ORDINARY HALOS:** STARS ALONE or STARS AND GAS if one of these levels beats the other by 4 in chi-square; otherwise LEVEL OPEN.
- **FRAGILE** if a counted row changes the first word.

Share of 1,000 invented skies, per cent (right word / wrong word):

| truth | canonical | alt |
|---|---|---|
| law at 0.76 | 72 / 0.2 | 69 / 0.3 |
| law on stars alone | 76 / 0.0 | 70 / 0.0 |
| law on stars and gas | 69 / 0.8 | 71 / 0.4 |
| halos | 87 / 0.4 | 84 / 0.2 |
| halos, 0.1 dex more noise | 77 / 1.0 | 73 / 0.9 |
| halos, 0.2 dex more noise | 29 / 9.9 | 24 / 10.7 |

With 0.2 dex the test cannot tell; a row covers it. The line is 6 and not LDR3's 9 because at 9 the right word would come in only about half of the skies in which the law is true. The wrong word stays at 1 per cent or less in the first five.

## Counted rows
Rings 60 to 250 kpc; without 60 to 100; sources behind z + 0.3; no calibration factor; divided by the random points' weights; redshift below 0.16; deep enough by the red galaxies' own edge; from 10.6 up; nothing within 0.7 dex (9,017 lenses, own simulated sample); own central speeds where known; gas rising from 0.3 to 1.5; halos at 3,000 square degrees, quenched below -10.8, below -11.3, with 0.2 dex more noise too, with stars of 1.0 and of 2.3.
**Reported, not counted:** without the heaviest step; old sky; fresh sky; lenses not in LVM1's stack; DESI redshifts only; no unmeasured target within 2.5 magnitudes inside 1 Mpc; rings to 630 kpc.

## Checks (`lgl1_checks.out`, all passed before this page)
Sums equal to LVM1's for the 1,636 lenses in both; the law's shear planted source by source comes back at level 0.998 and slope -0.001; planted halos within 0.3 per cent; cross shear p 0.80; no excess of sources near the lenses; random points in place of lenses give level +0.0001 and read NEITHER. (A first run failed the planted halos by 3 per cent in the widest ring: the value at a ring's mean radius is not its mean. Mended, all run again.)
Twins, real cross shear with a planted signal (`lgl1_twin_law.out`, `lgl1_twin_halo.out`): the law at 0.76 reads ONE CURVE OF THE LAW, halos read ORDINARY HALOS, on both footings.

## Attack, after the reading, whatever the word
Neighbours' own lensing beyond 150 kpc; wrong centres; satellites counted as lonely; source redshifts; shear calibration; few lenses dominating (leave out the strongest, each step, each strip); listed X-ray and pressure groups.

## Expected, written now
CANNOT TELL 0.4, ORDINARY HALOS 0.3, ONE CURVE OF THE LAW 0.25, NEITHER 0.05.

## What may be said
- ONE CURVE: light round the loneliest reds follows the law on what they hold, where this simulation's halos do not. Not that halos in general are excluded.
- ORDINARY HALOS: the lead of LDR2 dies by light as well.
- The two legs share the star masses and the lonely rule, not the data. If they disagree, that is stated first.

Termination line: LGL1; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
