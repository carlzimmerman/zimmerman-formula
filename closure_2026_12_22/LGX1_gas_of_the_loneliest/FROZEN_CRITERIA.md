# LGX1 criteria: do the loneliest red galaxies hold the hot gas that red galaxies are taken to hold?

2026-12-22. Written before any photon at a host was read, counted or printed. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical and alt are graded separately, never pooled. "Cold" always means cold dark energy, never a particle.

## Why
LDR1 to LDR3 weigh the companions' speeds of lone red galaxies against weighed stars (about 2 star masses), companions (0.05) and hot gas, taken as 0.9 star masses for all of them. For those with no neighbour within 1.0 dex of star mass inside 1 Mpc and 1500 km/s, the need is only 0.76 (canonical) or 0.66 (alt) of that sum. So the law leaves this room for hot gas (`lgx1_need.out`, mean of four bins of star mass):

| | room, star masses | its 2-sigma upper end |
|---|---|---|
| canonical | 0.21 +- 0.20 | 0.60 |
| alt | -0.05 +- 0.17 | 0.29 |

If X-rays show the usual 0.9 there, the law gives these galaxies too much pull.

## Known before
- HGR1: red central galaxies of log star mass 11.1 hold about 0.9 star masses inside 250 kpc by published X-ray stacks (0.25 keV, 0.3 solar). CGL2: crowded red galaxies shine, lonely ones could not be decided.
- LDR2's levels for sample A. LDR3's result on B and C was not opened for this lane.
- Seen in this lane: places, exposures, empty sky, known clusters, bright sources that are no host, planted gas. Nothing at a host.

## Sample (counts in `lgx1_sample.out`, `lgx1_power.out`)
- **Loneliest:** LDR3's samples A, B and C, log star mass 10.6 to 11.8, inside an eRASS1 tile on disk (87 tiles, nearly all on the equator, RA 125 to 233). Usable: **1,296, 826, 410, 173** at 10.6-10.9-11.1-11.3-11.8, together 2,705, median redshift 0.12, 100 s of exposure each.
- **With company:** lone by LDR1's rule (no neighbour within 1 mag), but with a neighbour within 1.0 dex: 762, 680, 562, 280. Weighted to the loneliest in star mass (0.1 dex) and redshift (0.02).

## Measure
1. Photons of 0.6 to 2.3 keV in seven rings, 0-30-60-100-150-200-250-300 kpc, in two colours (below and above 1.0 keV). Sources found in the tiles (chance below 1e-6) are masked, except one within 45 arcsec of the place itself. The same is done at 30 empty places per host.
2. **Zero level, twice:** the empty places, and the galaxy's own ring at 700 to 1500 kpc. Upper ends take the higher result, lower ends the lower one.
3. **Two parts fitted at once:** gas, and a central point (nucleus and X-ray binaries, power law of index 1.8). Gas: density (1 + (r / 10 kpc)^2)^(-0.555) as HGR1, ending at 300 kpc, 0.3 solar, 0.25 keV at log star mass 11.1 and growing as the root of star mass, absorption 3e20. One gas share f for all star masses; its light goes as f squared. Beam 1.12 times CGL2's width, as bright sources in these tiles show.
4. Hosts with a source of their own are set apart, all their light is given to gas, and they are added by their share of the weight.
5. Errors: one sky tile left out at a time, never below the counting error. Ends are 2 sigma.

**Result: f, star masses of hot gas inside 250 kpc.** Light gives the root of the mean square, never less than the mean, so an upper end is safe against a few rich galaxies; a lower end is not.

## Words
U and L are the ends of f; "room" is the 2-sigma upper end in the table above.
**Word 1, per footing**
- **GAS POOR, INSIDE THE LAW'S ROOM**: U below 0.9 and L not above the room. The law's prediction passes.
- **LESS THAN USUAL, MORE THAN THE LAW'S ROOM**: U below 0.9, L above the room.
- **GAS AS USUAL, MORE THAN THE LAW'S ROOM**: U at 0.9 or more, L above the room. The law overshoots there.
- **CANNOT TELL**: anything else.

**Word 2, light only, no pull, one word:** gas squared of the matched galaxies with company less that of the loneliest, both zeros. **COMPANY SHINES MORE** above 3 sigma, **LEANS TO COMPANY SHINING MORE** above 2, **THE LONELIEST SHINE MORE** below -3, else **NO DIFFERENCE SEEN**.

**FRAGILE:** a counted row changes the word. Rows are in `lgx1_grade.py`: metals 0.1 and 1 solar (the usual amount then reads 1.46 and 0.51, as in HGR1), slope 0.30 and 0.45, edge at 250 and 1000 kpc, the law's own temperature (both footings), 0.20 and 0.35 keV, one temperature for all, all light to gas, only 60 to 300 kpc without a central point, absorption 0 and 6e20, camera area x 0.9 and x 1.17, nuclei of index 1.4 and 2.2, beam 0.9 and 1.35, star mass below and above 11.3, redshift below and above 0.12, A, B, two halves of the sky, each zero alone, no masks, bright places kept in. A row counts if it knows f squared to 0.2 or better.

## What the test can do (`lgx1_power.out`, `lgx1_twins.out`; empty places in the hosts' role)
- With nothing or 0.2 star masses planted: GAS POOR in 30 of 30 skies, U about 0.5. With 0.9 planted: GAS AS USUAL in 30 of 30, 0.94 [0.78, 1.05]. With 0.6 it reads GAS POOR on canonical and mostly LESS THAN USUAL, MORE THAN THE LAW'S ROOM on alt.
- **The strength sits in the big galaxies.** Error of f squared per bin: 2.7, 0.4, 0.17, 0.07. Below log 10.9 the test sees nothing; at 10.9 to 11.1 little. The row "log mass below 11.3" has about 0.15.
- **The room rests on one level for all sizes.** Taken alone, LDR2's top bin (q 1.01, error 0.38 in ln) would leave room for 0.9. So the bins 11.1-11.3 and below 11.3 matter most for the law, and are told next to the word.

## Checks before reading (`lgx1_controls.out`)
KA1 light of planted gas against HGR1's arithmetic (5 per cent); KA2 known clusters at these redshifts against their catalogue (0.80 to 1.25); KA3 empty rate flat from ring to ring; KA4 empty places as hosts give no gas (3 sigma); KA5 beam (0.75 to 1.3); twins right in 24 of 30 or more. If one fails: NOT EVALUABLE until the cause is in DEPARTURES.md.

## Expectation, written now
GAS POOR 40 per cent, GAS AS USUAL 35 (canonical) and 40 (alt), CANNOT TELL 15, the rest LESS THAN USUAL. Word 2: COMPANY SHINES MORE or LEANS 60. Ordinary halos also expect less gas light round lonelier galaxies, so GAS POOR would keep the law alive there and would not favour it over halos.

Termination line: LGX1; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
