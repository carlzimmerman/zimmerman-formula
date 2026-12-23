# SAC1 second program: report

Blind: I opened only the writer's page, the criteria and the amendment, and saw no number of the first program's reading. (Its reach numbers stand in the criteria.) In `_external_data/sac1/` I used only `given.csv` and the star models.

## Words
| | canonical | alt |
|---|---|---|
| First word (the same on both) | NO DIFFERENCE THAT MATTERS, **on the edge of YOUNGER IN CROWDS** | same |
| Lane word by the numbers | CANNOT TELL | CANNOT TELL |
| Lane word with the checks | **none: C2 fails for dust** | **none: C2 fails for dust** |

Undivided, m alone would say DO NOT MAKE IT. Divided by my share it cannot tell, so the two do not agree.

## Numbers (4,947 discs, 87 cubes of 40 Mpc, 97 groups)
- A, Dn4000 left over on y: **-0.0283 +- 0.0096** (cubes 0.0090, shuffles 0.0096). That is 2.95 errors; the line is 3. With the cube error alone it is 3.1 and the word would be YOUNGER. Size plus 2 errors is 0.048, under 0.066.
- H-delta left over on y: +0.22 +- 0.15 A, the same way (younger).
- r - z: -0.000 +- 0.004. r - WISE: -0.032 +- 0.020.

| m | canonical | alt |
|---|---|---|
| colour part | -0.0082 +- 0.0055 | -0.0080 +- 0.0054 |
| marks part, undivided | -0.0031 +- 0.0036 | -0.0031 +- 0.0035 |
| **whole**: m, chance, libraries | **-0.0113**, 0.0072, 0.0011 | **-0.0111**, 0.0069, 0.0010 |
| **by share**: m, chance, libraries | **-0.0364**, 0.0360, 0.0112 | **-0.0363**, 0.0332, 0.0110 |

- Share of the hidden spread my marks see: **0.11** in the main library (0.08 to 0.28 in six). Dn4000 alone: 0.00 to 0.02. Hidden spread 0.09 to 0.13 dex.
- Extra rows, no vote (`s2_read.out`): the joint word is CANNOT TELL in all seven. Undivided, six say DO NOT MAKE IT and tilt below 60 cannot tell. Signal to noise 15 and up gives the largest size: -0.021 +- 0.009 whole.

## Checks, all before the reading
- C1, 100 shuffles: PASS. At most 1 of 100 beyond 3 errors, mean within 0.23 errors.
- C2, metals pushed: PASS in the main library, found 1.19 (alt 1.18) times undivided. By share it is found 11 times over.
- C2, dust pushed: **FAIL**, found 2.9 times. In my main library dust makes almost no mass error at one colour (0.1 more dust: -0.001 dex), so an error of -0.10 dex through dust is not a real case there, and the ratio means little. Taking the traits' own spread at one colour instead of a push gives 0.62 for metals and -0.8 for dust.
- Across the other libraries the pushed check passes for metals in 3 of 5 and for dust in 1 of 5.

## How
- Match: nearest spectrum within 3 arcsec among those within 500 km/s; cuts as in criteria 3. 5,870 matched.
- Libraries, 40,000 each: `main` (delayed fall, bursts, cuts), `smooth` (neither), `bursty`, `steps` (seven free age steps), `lowdust`, `grown` (old stars poorer in metals). Metals -0.96 to +0.40, dust as a power law with more on stars under 30 Myr.
- Fit: weights 1/error^2, a level per `like` group, squares in star mass and gas share, straight lines in log distance and tilt. For A: r light (square), g - r (cubic), distance, tilt. The library's mean mass is taken off, and the terms are out before the cubes are used.

## Changed before the reading, never after
1. Library weights. The first try forced the weights to reach the discs' wider Dn4000, and 270 to 570 models ruled in five of six libraries. Now spread the library cannot reach is added as scatter without news. Shares fell (main 0.15 to 0.11). `s2_library_first_try.out`.
2. y is set against its own group's mean before it is multiplied by S. With S times y as written, C1 failed on its mean (by share +0.59 and +0.69 errors; alt whole +0.31). `s2_check_first_try.out`.

## What I question
- **S times y** leaves S times the group's mean y in the fit, and that is not taken out by levels. Worth checking in the first program.
- **Dividing by the share** assumes the error is like the whole hidden spread. When the share is small it only blows up the noise: with 0.11, CANNOT TELL is close to certain whatever the sky says. The word then depends on the library more than on the discs.
- **C2 for dust** has no meaning where dust makes no mass error at one colour.
- **The first word** hangs on 0.05 of an error. It should not be quoted without that.
- My share is well below the 0.26 to 0.83 in the criteria. My histories leave more old, hidden mass at one colour, and I count the discs' extra Dn4000 spread as scatter.
- Weak points of mine: filter curves are simple four-corner shapes; colour errors (0.03 in r - z, 0.06 in r - WISE) are assumed; no gas lines and no warm dust in the models; H-delta is not mended for emission; the fibre sees only the middle of a disc.

SAC1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
