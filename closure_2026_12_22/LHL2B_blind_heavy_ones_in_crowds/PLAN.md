# LHL2B plan, frozen before any real speed is read

Written 2026-12-23 03:08:35 EST. Seen of DESI so far: numbers of companions by class and ring (`desi.py count`), and median star masses of the centres. **No speed.** Everything about the simulated skies has been seen (`known.out`), and one view of the box was run through the whole program as a stand-in for DESI. Of the page's own lane only FROZEN_CRITERIA.md was read.

## The statistic
- Width in each of 3 classes (N 2, 3-4, 5-8) and 4 rings: two bell curves of equal share, the narrow one 0.4 times as wide as the other, plus a flat share free in each ring and class; |dv| below 2,000 km/s, bins of 20 km/s, maximum likelihood. One bell plus flat was tried first: it describes the box badly (lower ln likelihood by about 250 in a sample of DESI's size) and has power 3.7 sigma instead of 4.3. Among ten shapes tried this one had the highest likelihood in the box. Two others had slightly more power (5.0 and 4.9 against 4.7 by a simpler count); not taken.
- S = sum of w times ln width. w is the best contrast between t 0 and t 1.25, given the expected errors, with one free factor per class. Scale: S changes by 1.25 between those two t.
- The box: 96 directions evenly over half a sphere, one in five unmeasured, 15 km/s on a difference, lost galaxies taken out at random down to the main number, t from -0.5 to 2 with crowds picked anew at each t. Smooth curve in t; straight lines beyond the ends.
- Small-number shifts of the widths are taken off, from made-up samples of DESI's numbers.
- Error: DESI's 40 patches (groups on the sky, seed 4) left out in turn; the box's 27 rooms left out in turn; added in squares. n0 = (S - S(0)) / error, n1 = (S - S(1)) / error. Words as on the page. t's range: S less and plus one error.

## What the page leaves open, and my choice
- A companion between 1,500 and 2,000 km/s may be heavier than the centre by the page's letter: I take only lighter or equal ones.
- "Measured" = flag 0 or -1; "own redshifts only" = flag 0.
- The further flat share: my fit has one, free in each ring and class, on both sides, always. So that row is in the main row.
- "Two outer rings for the factor only": the plain mean of rings 3 and 4 is the factor.
- Pull changed: the box's ln widths moved by the page's numbers.
- A row makes word A FRAGILE if A changes, word B if B changes in that footing. The two z halves count as rows.
- W1 and W2 as in LHL1's score part, W2 = 5.87 / 6.07 plus the change of the row of 2 per Mpc against the sky "one", t 0.

## Known answers (known.out)
(a) PASS 0.02, 0.49, 0.98, 1.45. (b) PASS +0.003 (single halves up to 0.13 off). (c) PASS, Simba 1.37 +- 0.47. (d) PASS 4.3 sigma. (e) PASS, wrong marks read 0.35 for 1.0. So the real sky may be read, once, with `real.py real`, then `score.py words`.

LHL2 blind; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled
