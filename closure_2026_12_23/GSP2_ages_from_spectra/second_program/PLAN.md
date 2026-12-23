# GSP2, blind second program: the choices the rules leave open

Written 2026-12-23 from FROZEN_CRITERIA.md and ADDENDUM_A1.md, before any age was set beside a speed or a gas share. Seen so far: row counts and column ranges of the age tables, and that the tables load. No slope of any kind.
Not opened: the lane's own programs, results, departures, commits. Known: GSH1 and GSP1, as the rules allow.
Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled.

## Match
- FASHI: atlas centre of the disc's own atlas row. ALFALFA: listed optical place. All 24 age files together.
- Among fibres within 3 arcsec AND 500 km/s (c times the listed redshift, against the listed cz), the nearest. The quality cuts come after this choice, so a poor nearest fibre loses the disc.
- The same place listed twice (repeat spectra, below 0.05 arcsec apart): the one with the higher signal to noise.
- Colour: g - r of the atlas (FASHI), SDSS g - i (ALFALFA, kept from -0.3 to 2).
- For ALFALFA the star masses hang on the atlas g - r. Rows r4, r5 and control 4 use that colour, because the rule speaks of the star masses' own colour slope. Its atlas row is found again by place, half-light axis and axis ratio.

## Fit
- y on: a level for each 0.25 dex step from log mass 9, one slope with mass, and the named columns. All are solved in one go. Steps with fewer than 20 discs are left out.
- Huber weights at 1.5 times the scale, scale = 1.4826 times the middle of the absolute leftovers, renewed at each turn, up to 40 turns.
- Redraws: 200, the same draws for B0, B1, B2 and A2, so T is formed inside each redraw. The scale is found again in each redraw.

## Made-up samples (false trends and controls)
- Forward: the listed masses, sizes, colours and ages are taken as the truth. Speeds follow from them, plus 0.08 dex. Then new errors are put on star mass (0.12), gas mass (listed), and age (listed). Ring, gas share, ordinary mass, density slopes and forecast are worked out again from the blurred masses, on the full sample, before the discs with spectra are cut out.
- This way the made-up samples also hold the part of a false trend that comes from ages telling which star masses are off. Drawing the truth behind the listed masses instead would miss that part.
- False trend = mean of 20. Its own error (spread over root 20) is printed, not added.
- False trends are made for each sample, footing and row.

## Errors
- Chance: standard deviation of the 200 redraws.
- Shifts: gsh1.SYS one by one; half of (0.16 less 0.08) for the star-mass error; the width slope through gsh1.J cov; the rule's lean as elean times gas share. As in gsh1.judge, a shift changes the forecast (or the speed), not the columns.
- Ages at one colour: leftover of Dn4000 after a least-squares fit on mass steps, mass and colour; star masses in the forecast up by 0.10 dex per standard deviation of it. Counted in B0, B1, B2 and A2; for A left out of the first word's error (addendum) and printed beside it.
- T has no full error in the rules: only its 2.5 and 97.5 per cent points over the redraws.

## Words
- Gate, words and lane word as written. B0's gate uses the slope after false trends.
- Sample guard: control 2 or 3 failed gives CANNOT TELL for any first word, control 4 failed gives UNDECIDED in place of BEYOND. The guard holds in the rows too.
- CONTESTED by the measured curves: if their A is more than 3 joint errors from the A of ANY voting sample.
- Rows: each row is run through everything and gives a lane word from both samples. r11 changes FASHI only. A row with no vote in either sample gives no word and is printed as such.
- r1: H-delta with its sign turned. Kept: listed error above 0, value from -10 to 15. All other cuts stay.
- r2: half-mass size of stars and gas: two thin exponential discs; stars from the half-light axis, gas half inside 0.55 of the hydrogen radius (GSP1's number).
- r4, r5: star masses up by 0.4 or 0.8 times (g - r less 0.6); gas share, mass, lean of the width rule and density slopes follow; discs that leave the mass range are out.
- r9: FASHI atlas tilt, ALFALFA SDSS tilt, as each sample uses.

## Controls
- Real ages and colours, speeds made up as above, 40 samples each, canonical, full pipeline with errors and words.
- 1: average slopes less false trends (other seeds). 2: -0.063 times true gas share. 3: speed rises with true Dn4000; slope set so that B0 is -0.063 on blurred masses; age blurred by its error and 0.05 more. 4: true star masses up by 1.5 times (g - r less 0.6). 6: 0.27 per unit of Dn4000.
- 5: ages shuffled in blocks of 25 discs next to each other in ordinary mass, on samples of control 3. Pass: A within 3 chance errors in at least 38 of 40. `mutate` then does it on the real speeds and exits 1.

## Measured curves
- The discs of gsh1_edge.prep(apertif + wallaby). Position, half-light axis from the atlas row, velocity from the kinematic table. Match as above. Speed miss at the last ring from gsh1_edge.misses. Mass steps of 0.5 dex with at least 5 discs, as gsh1_edge does.
- Error of A: 300 redraws, and shifts of star scale 0.10, gas 0.04, star size 0.05. False trend: 20 of gsh1_edge.fake with ages blurred by their errors.

## Seeds
Base 23122026; each use adds its own number, printed in the program. Order: planted slopes, controls, then real speeds. The program that reads real speeds with ages refuses to start unless the controls' file exists.

## Note added after the first two rounds of controls, still before any real speed was set beside an age
- **Round 1** (controls_v1/): one false trend, made from the real ages, was taken off every made-up sample. Controls 1 to 4 passed. Control 5 failed in both samples, because shuffled ages need their own false trend.
- **Round 2** (controls_v2/): each made-up sample got its own false trends, as a real sample does. Control 5 passed. Control 2 failed in both samples: PASSENGER came in none, but DOES NOT CARRY IT in 21 (FASHI) and 32 (ALFALFA) of 40, where 34 are asked.
- **Cause found:** I took the listed masses as the truth and blurred them again. So the made-up samples were too wide, their false trends too small, and age's slope came back 0.006 to 0.008 too high with the law true. That is a fault of my program, not of the rule, and it would sit in the real numbers too.
- **Repair:** before the blur, listed star masses are drawn in towards their usual value at the same gas mass, size, age and colour (a curved fit), by the factor root(1 - error squared / spread squared); gas masses likewise. The blurred sample then is as wide as the real one.
- **This is the last change.** Round 3 is run once. Its passes and failures stand, with the guard as written above: control 2 or 3 failed gives CANNOT TELL, whatever the word would be. That word is printed beside it.
