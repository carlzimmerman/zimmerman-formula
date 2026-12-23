# LGL1 result: the light bent by the loneliest red galaxies does not choose

**Word: CANNOT TELL, on both footings. No counted row changes it.**

Weak lensing round 4,053 of the loneliest red galaxies fits one curve of the law about as well as it fits the simulated ordinary halos. It neither supports nor contradicts a result from the speeds of companions. Information only: adopts nothing, moves no gate word. Criteria were written before the reading (`FROZEN_CRITERIA.md`, committed as a1379f008f); what departed from them is in `DEPARTURES.md`.

## Numbers

Need over held at log star mass 11, and how it changes per factor of ten in star mass (ln need/held = a + b (log M* - 11)). Held is weighed stars plus 0.05 and 0.9 star masses of gas. One curve of the law means slope 0.

| | canonical | alt |
|---|---|---|
| measured level | 0.71 (0.56 to 0.90) | 0.62 (0.49 to 0.80) |
| measured slope | +0.36 +- 0.71 | +0.43 +- 0.71 |
| level if the slope is 0 | 0.75 (0.64 to 0.86) | 0.66 (0.55 to 0.78) |
| ordinary halos, read the same way | 1.09, slope +1.53 | 0.96, slope +1.62 |
| halos, 0.1 dex more noise in star mass | 1.04, slope +1.39 | 0.92, slope +1.47 |
| chi-square of the law (19) | 24.2, p 0.19 | 23.9, p 0.20 |
| chi-square of the halos (20) | 24.9, p 0.20 | 24.9, p 0.20 |
| halos less law (6 needed) | +0.7 | +1.1 |

Stars alone would be level 0.69, stars and gas 1.0. Canonical: LEVEL OPEN (stars alone better by 2.7; 4 needed). Alt: STARS ALONE (better by 5.9). This second word is not firm on either footing: on alt two of 17 counted rows drop it (without 60 to 100 kpc, and lenses deep enough by the red galaxies' edge); on canonical several rows would grant it.

Level per step of star mass, canonical, each on its own:

| log star mass | lenses | measured | halos |
|---|---|---|---|
| 10.3 to 10.6 | 663 | 0.78 (0.29 to 1.49) | 0.74 |
| 10.6 to 10.9 | 1,201 | 0.64 (0.35 to 0.95) | 0.86 |
| 10.9 to 11.1 | 963 | 0.61 (0.37 to 0.90) | 1.00 |
| 11.1 to 11.3 | 720 | 0.86 (0.58 to 1.16) | 1.28 |
| 11.3 to 11.8 | 506 | 0.86 (0.61 to 1.11) | 2.34 |

## Why it does not choose

- **The rings disagree.** Without 60 to 100 kpc the balance leans to halos (-3.6). Without 250 to 400 kpc it leans to the law (+5.4). Neither reaches 6.
- **The heaviest step fits neither.** Inside 160 kpc its signal is far below the halos (23 +- 26 and 38 +- 19 against 134 and 90 Msun/pc^2). At 250 to 400 kpc it is as strong as the halos (35 +- 7 against 36) and above the law (16). Leaving the step out does not decide either (+1.2).
- **We were somewhat unlucky.** If the law were true at 0.76, a balance this low comes in 5 to 7 per cent of invented skies. If the halos were true, one this high comes in 2 per cent (5 with 0.1 dex more noise in the star masses). With 0.2 dex it is ordinary, and then this test has no power.

## What can be said besides

- The pull is there: chi-square 115 for 20 against no signal.
- The simulated halos as they stand pull too hard: the sky has 0.69 +- 0.07 of their signal (0.72 +- 0.07 with 0.1 dex). The judge allows them 15 per cent of common error, which is why they survive. This is post hoc.
- With one free level each, halos fit slightly better (22.3 against 24.2 canonical, noise only). So what hurts the halos here is their strength, not their slope with star mass.

## Attack (`lgl1_attack.out`, `lgl1_after.out`, `lgl1_centre.out`; halos less law, canonical / alt)

| attack | outcome |
|---|---|
| neighbours' own lensing | measured neighbours add at most 0.8 Msun/pc^2; taken off: +1.2 / +1.6 |
| wrong centres | every simulated halo 30 kpc off its galaxy: **-4.1 / -3.7**, the largest shift in this table; still no word |
| satellites counted as lonely | 0.4 per cent in the simulation; one in a hundred would change nothing |
| near listed X-ray or pressure groups | 23 lenses; without them +1.5 / +1.9 |
| source redshifts | sources behind z + 0.3: +0.6 / +0.6; only Z_B 0.5 to 1.2: +1.2 / +0.6 |
| shear scale | times 0.95 to 1.10: +1.8 to -1.2 / +1.9 to -0.7 |
| few lenses dominating | without the strongest 0.5 to 2 per cent: +1.4 to +0.2 / +1.8 to 0.0 |
| one strip of 40 left out | -1.3 to +2.3 / -1.0 to +2.7 |
| four separate lots of random points | -1.2 to +2.8 / -0.8 to +3.2 |

## How firm

CANNOT TELL is firm: no counted row and no attack reaches 6 either way. The level is known to about 25 per cent, the slope hardly at all.

**Strongest objection:** the inner ring carries the lean to the law, and it is the ring most hurt by wrong centres. With halos a little off centre the balance leans to halos. In the other direction, 1,636 of these lenses were already in LVM1's stack, so the level near log 11 is partly old news; the 2,417 others give +0.5 / +0.8.

**What would settle it:** about twice as many lenses of the same kind would bring the right word in roughly 9 of 10 skies, if the star masses carry no more than 0.1 dex of extra noise. That means new sky (for example the DECADE shapes that WFI7 and SUP2 prepare), not another cut of this one. Do not rerun on KiDS.

LGL1; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

**Note, 2026-12-23 ([OLR1](../../closure_2026_12_23/OLR1_outer_light_again/RESULT.md)).** The rule for lone galaxies hid some light beyond 300 kpc. With that repaired: halos less law +1.6 / +2.0 (+0.7 / +1.1 here; 6 needed). CANNOT TELL as before.
