# OCL2 RESULT: small star clusters are slow along the line of sight too. Dropped fast stars do not explain OCL1

TEST lane. INFORMATION ONLY: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled. Rules: `FROZEN_CRITERIA.md`, committed alone before any DR4 speed was looked at; programs and 200 made-up samples committed before the reading. One new program; the second program's width finder from OCL1 was run beside it.

## Words
| | canonical | alt |
|---|---|---|
| **Small clusters** | **SLOW ALONG THE LINE OF SIGHT TOO**, R = -4.1 | **the same**, R = -4.8 |
| **Big clusters** | **NO DROPPED STARS SEEN** | **the same** |

R is the log chance of the law's speed over the speed OCL1 found across the sky. The line was -2.0. A true law went that low in 1 of 100 made-up samples; the lowest was -2.0. **OCL1's word stands:** the claim that small clusters follow the galaxies' law is RULED OUT, FRAGILE (that word still hangs on the clusters' masses).

## Numbers (A: 0 = Newton, 1 = the law; canonical / alt)
| | along the line of sight | across the sky, same clusters |
|---|---|---|
| 40 small clusters, 295 stars | +0.35 / +0.33 (+- 0.33; 0.5 with all doubts) | +0.45 / +0.43 (+- 0.03) |
| 51 big clusters, 1,285 stars | -0.01 / -0.02 (+- 0.16) | +0.30 / +0.29 (+- 0.05) |

**What A alone can say is weak:** its full error is 0.5. The word comes from R, which weighs the two speeds against each other and was calibrated on made-up samples. The test cannot tell OCL1's speed from plain Newton.

## Does it hold up?
- **Giants.** They sit 0.6 km/s below dwarfs, about what the stronger redshift at a dwarf's surface should do. Taking that out moves A by 0.38, so I tested it (after the reading): **without any giants and without any correction, the small clusters judged alone give R = -3.3 / -3.8.**
- **Doubles.** The main reading lets the big clusters say how many doubles there are. Without giants, R stays at -3.4 or lower for any share from 0.1 to 0.6. In 12 made-up law samples with fewer doubles in the small clusters than in the big ones, R never fell below -1.5.
- **Starred rows, all on the same side of 0:** small clusters alone, giants in, -0.5 / -0.9; errors below 1.5 km/s -2.6 / -3.3; below 2 km/s -0.9 / -1.4; five stars or more -3.2 / -3.7.
- **The other writer's width finder reads A = 0.747 / 0.718, just under its line of 0.75.** By the letter that is not FRAGILE, by a hair. With the errors as quoted it reads 1.03 / 1.00, with 1.6 times 0.86 / 0.84. On 12 made-up samples of these stars it read 0.43 to 1.10 for a true law and 0.28 to 0.79 for half-way, so it can hardly tell them apart. It gives this result no support.
- **One group goes the other way:** 9 clusters beyond 500 pc, 43 stars, A = 1.34 +- 0.42, R = +3.0 / +3.2. The 31 nearer ones: A = -0.17 +- 0.42, R = -8.6 / -9.5. With three to eleven stars each, and some plain strangers among them, I put little weight on it, but it is there.

## OCL1's odd sample
The one line-of-sight sample that disagreed (Gaia DR3, 20 small clusters, 1.36 +- 0.25) was built on DR3's quoted errors. With errors 1.3 times larger it reads 0.78 +- 0.35, which fits both answers. Hot and very red stars made part of it: 0.93 +- 0.20 without them. Giants did not. In DR4 the errors for stars of this kind are a third smaller (0.61 against 0.92 km/s). (`ocl2_odd_sample.out`)

## What it means
- The way out that OCL1 left open, a member list without its fast stars, is closed for the big clusters and unlikely for the small ones.
- The rest is as in OCL1. A weak pull alone does not switch the galaxies' law on. That fits form B, and ordinary gravity says the same, so it is **no win over halos.** MOND with the Milky Way's outside pull is **not** ruled out.
- What still holds OCL1 back is the clusters' masses: a quarter of the listed mass would bring them near the line. Here too, that row reads only R = -0.1 / -0.4.

## Slips, said openly
- The frozen page asks for a row with errors below 2 km/s. The reading program left it out; it was run right after with the same code (`ocl2_after.py`).
- The cut of three stars per cluster was chosen on made-up samples, before the reading; the first choice had been five (`ocl2_mock_choice.out`).
- My guess, written first, was R between the lines and A about 0.6. It was wrong.
- After the reading, and so without a vote: `ocl2_after`, `ocl2_mock_share`, `ocl2_odd_sample`.

## Data
Gaia DR4 (`gaiadr4.gaia_source` through `gaiadr4.dr3_neighbourhood`), ESA's public archive, 25 December 2026: 44,354 of 44,365 stars found, 7.1 MB, kept outside the repository; `ocl2_fetch.py` gets them again. DR4's own validation (arXiv 2612.02792) finds the quoted speed errors too small by about 1.6 in open clusters, doubles and the clusters' own motion included. Here they come out 1.1 times too small once doubles are allowed for.
