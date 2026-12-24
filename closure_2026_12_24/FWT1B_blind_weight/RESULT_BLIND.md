# FWT1B: blind second program for question 1 of FWT1

2026-12-24. Written from [the FWT1 page](../FWT1_threshold_weighs_faint_satellites/FROZEN_CRITERIA.md) by its own method, before seeing any number of the first program. Also read: SDR1's list of 26 satellites and the arrival times in its two main run files. Nothing else of FWT1 was opened. The page itself says which satellites should miss and which word is expected, so this program is blind to the first one's numbers, not to that expectation. Question 2 is not touched. Program `fwt1b.py`, output with the full table `fwt1b.out`.

## Answer

| footing | G | N3 | G_law | N3_law | word |
|---|---|---|---|---|---|
| canonical | +0.093 | 4 | +0.299 | 10 | **PART OF THE WEIGHT, FRAGILE** |
| alt | +0.054 | 3 | +0.278 | 8 | **THE THRESHOLD GIVES THE WEIGHT, FRAGILE** |

At the middle, stars move 24 / 13 per cent faster than the cold dark energy at the threshold asks; without the threshold they move about twice as fast as asked.
Three errors or more off: canonical Draco +7.6, Ursa Minor +4.1, Eridanus IV +3.3, Leo II +3.2; alt Draco +6.3, Hercules -3.4, Eridanus IV +3.04.

| row | canonical G, N3, word | alt G, N3, word |
|---|---|---|
| stars 1 per light | +0.095, 4, PART | +0.058, 5, PART (turns) |
| stars 4 per light | +0.068, 3, GIVES (turns) | +0.038, 3, GIVES |
| D0 at arrival | +0.083, 5, PART | +0.044, 3, GIVES |
| edge at 3 half-light radii | +0.097, 4, PART | +0.060, 4, PART (turns) |
| speeds one error lower | +0.035, 3, GIVES (turns) | -0.006, 3, GIVES |
| classical nine (not counted for FRAGILE) | +0.068, 3, GIVES | +0.029, 1, GIVES |
| faint seventeen (not counted for FRAGILE) | +0.103, 1, PART | +0.063, 2, GIVES |

Beside, no vote: the ordinary halo (1e9 Msun, concentration 21) has G -0.116 and N3 5; it asks for too much speed. Slope of log(measured / predicted) with log Rh: threshold -0.247 +- 0.067 / -0.240 +- 0.067, law -0.325 / -0.324 +- 0.080, halo -0.086 +- 0.076.
Sabotage, D0 = 0.741: G -0.358 / -0.398, N3 21 / 21, NO HELP on both, as it must.

## What I chose where the page is open

1. D0 at arrival: D0 times H/H0 to the first power, each satellite's own arrival time, H0 = 67.4 (the page names none for this row). With the square no word changes.
2. Edge: the charge inside stays, so past the edge its pull falls as 1/r^2. The law beside gets the same edge; without one the words are the same.
3. Speeds lower: the measured speed minus its error, the error itself kept.
4. "The last two" rows are the nine and the seventeen. If the speeds row were one of the two, both footings stay FRAGILE.
5. "At most 3" is used unchanged for the nine and the seventeen.
6. The halo has the pull of the stars added. Without it: G -0.115, N3 5. The slope is a plain line, no weights.

## What I checked

- The vote uses one integral instead of two: each shell counts with the volume of the cylinder inside it. Stars alone: 8e-11 from the closed form. D0 = 0 gives the law back to 1e-13. Push against pull: 5e-16.
- A second route draws 400,000 stars per satellite from the distribution function and reads the spread off them: worst difference 0.43 per cent in 104 cases. Stars alone: 0.05 per cent.
- Drawn stars of Bootes I and Segue 1 followed for 24 crossings keep the predicted spread within 0.3 per cent.

## What is weakest

1. **alt's word hangs on one satellite.** Ursa Minor is 2.950 errors off, the line is 3. Predictions lower by 0.45 per cent make N3 4 and the word PART. The page asks for 1 per cent accuracy, which cannot settle this word.
2. **canonical misses by one satellite.** G is inside its line (0.093 against 0.10); only N3, 4 against 3, fails. Leave out one of the four misses and the word is GIVES.
3. **Where the speeds were measured.** The page takes the spread inside the half-light radius; the list does not say how far out the measured stars lie. For the whole ball the prediction is higher: G +0.014 / -0.022, N3 3 / 3, GIVES on both.
4. **The middle hides a trend.** In 21 / 22 of 26 the threshold rules at every radius, so the predicted speed goes almost only as the root of the size. Compact satellites move faster than that, wide ones slower, by 3.7 / 3.6 errors in the slope.
5. A Plummer ball with exactly equal spreads cannot strictly exist in a pull that stays constant into the centre: its distribution function drops below zero there. That touches fewer than 1 star in 10,000 and changes nothing here.

FWT1B; information only; adopts nothing; no gate word moves; kappa = 1/2 and 5.41 FITTED; footings never pooled
