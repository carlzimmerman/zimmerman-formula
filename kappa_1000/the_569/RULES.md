# The 569 routes that never say where a large number comes from: rules, fixed before any was worked

24 December 2026, on Carl's request. **Information only: adopts nothing, moves no gate word.** kappa = 1/2 and 5.41 are FITTED; footings never pooled.

## 1. What is asked
Of the 1,000 routes, 606 fail none of the [seven quick tests](../seven_tests/README.md). 37 of them name something that could supply a large pure number; all of those have been worked. The other 569 say nothing about it. Does any of them, once it is finished, give kappa?

**A correction first.** The page on [the last 25](../seven_tests/last25/README.md) says that these 569 "are neither tried nor refuted". Ten of them had been worked through in the first round (ELAST-070, GEOM-089, GAUGE-002, GRAV-061, QGRAV-068, COSMO-069, GLOBAL-076, OWN-004, OWN-053, OWN-079). So 559 are untouched. The ten stay in the pile, as rows with a known outcome.

## 2. How
- 23 workers, 25 rows each, by [BRIEF.md](BRIEF.md): a short working for every row, with the number it gives if finished, and not a full page as for the 25.
- **The workers are not told which kappa is wanted.** The brief and the sheets do not contain it. They may still know it from elsewhere (it stands in the repository's commit lines), so each is asked at the end, and the answers are printed. Because they do not know, they do not say MISS or CANDIDATE. They say NUMBER, and the program decides.
- **Rows with known outcomes.** Besides the ten above, six routes from outside the 569 are hidden among them: FOUND-076, OPT-023, SELF-039 (each FREE), ELAST-074 (first MISS, then FREE, 8.7), OWN-066 (MISS; 14.6, 6.4 or 3.3), QGRAV-077 (MISS; 10). The workers are told that some rows have a known outcome, not how many, which or what.
- The key that says which number is which route is drawn before the start. Its fingerprint is in [fingerprint.txt](fingerprint.txt); the file follows afterwards.

## 3. Words
From the workers: **DEAD** (a step is false; which) · **FREE** (no step is false, but something has to be chosen; what) · **OPEN** (a well-posed calculation remains that could not be done there) · **NUMBER** (it holds, nothing is chosen, one number).
From the program: a NUMBER is a **MISS** outside 0.29 to 0.83 on both footings, else a **CANDIDATE for a second look**. alt is canonical divided by 1.21.
**A number near 1/2 that needed a choice is not a candidate.**

## 4. The check of the workers
Seven known rows did not end DEAD: the six above and GAUGE-002 (FREE). Passed if at least 4 of the 7 come back with a word other than DEAD, and at least 2 of the 3 with a number come back with a number on record for them, within 10 per cent. If it is not passed, that is said at the top of the result, and every DEAD is quoted as one worker's word only.

## 5. A second look
1. Every CANDIDATE goes to two further workers who know neither the first result nor why the row was sent. It stays one only if both get the same number with nothing chosen.
2. Every OPEN is worked once more, in full, at most 20 (by lot if there are more, seed 20261226).
3. 75 rows by lot (seed 20261227), taken from all the rest, are worked a second time by three workers who do not know the first result. This says how often a word would change.
4. For at least 30 rows by lot (seed 20261228) the one who runs this redoes the deciding step. A page whose deciding step does not stand up is corrected and the change stated.
5. Every formula is worked out by program, not by the workers' own arithmetic.

## 6. Is 1/2 special among the numbers that come out?
From all rows that end in a formula without a free symbol, whatever their word, the program counts how many first readings fall in the window 0.29 to 0.83 (canonical), and in the two windows of the same width on a logarithmic scale just below and just above it (0.101 to 0.29, 0.83 to 2.38). If the middle count is larger than the mean m of the other two by more than 2 sqrt(m), that is called an excess and looked into. If not: no excess.

## 7. Guess written first
DEAD 55 to 80 per cent, FREE 15 to 40, OPEN under 5, NUMBER 1 to 6. No CANDIDATE that survives the second look (98 in 100). 5 to 15 per cent of the first readings with a number fall in the window, and there is no excess. The second reading changes the word of 1 row in 4 or 5, mostly between DEAD and FREE.

## 8. Limits known beforehand
All workers are copies of one language model. 25 rows in one sitting is quick work: a DEAD here is weaker than one on the 61 full pages. "FREE" says that nobody has found what fixes the missing number, not that nothing can.

Termination line: the 569 of kappa_1000; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
