# WGH1 amendment A1: no boost correction

2026-12-22. Committed with the programs and the checks, before any tangential shear of the pairs was printed or read. (The program stores it with the counts; no output shows it.)

**What happened.** Check (c) of section 7 failed: the boost (sources round the pairs over sources round random points) is 0.86 in the innermost ring of the near group and 0.90 in one ring of the middle group; 0.9 was the line. By section 7 the lane stops until this is understood.

**What it is** (`wgh1_boost.py`, counts and weights only).
- The number of sources differs from place to place by about 30 per cent (depth, holes). A few hundred pairs can therefore lie on slightly emptier sky as a group: the middle group reads 0.95 +- 0.01 to 0.02 in all rings alike, out to 1000 kpc. That is a matter of place, not of distance from the pair.
- Pairs may lie on small closed spots (2 to 5 per cent of the members), random points may not.
- In the innermost ring of the near group (60 to 71 kpc, about half an arcminute) the galaxies' own light hides sources: 0.86 +- 0.04.
- **No ring shows an excess** (highest 1.03 +- 0.03). Section 5's correction is made for an excess, that is for galaxies near the pair that pass for sources. There is no sign of any.

**The change.** Dividing by the random points' weights, as section 5 says, would make the pairs too light by the deficit, about 3 to 4 per cent. Instead the pairs' shear is divided by the pairs' own source weights; random signal subtracted as before. The frozen recipe is kept as a row, and half the difference between the two joins the systematic error. Check (c) becomes: no ring more than 3 errors above 1. The change makes alpha larger, which helps the slow fall, not the case against it.

Also: check (d)'s random points go through the same changed formula.

**Also fixed before the reading:** `wgh1_score.py` and `wgh1_score_blind.py`, the three readings of section 6. In the third, the row with all halos times alpha is run at mu_K 0 only.

WGH1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
