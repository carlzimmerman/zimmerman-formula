# WBM15 rules, fixed before any position is read: do hidden stars make our fast pairs fast?

2026-12-24. **Information only: adopts nothing, moves no gate word; the registered label stays UNDECIDED.** kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled. Form B predicts Newton for wide pairs, so neither Newton nor hidden stars is a win for it.

## Why

272 of the 7,386 near pairs move faster than 1.2 times circular; orbits and errors make about 31. WBM6 blamed hidden stars, from indirect signs; two in three fast pairs showed none. WBJ3 needs a hidden star in a quarter of the pairs, or a slow one (over 30 years) in 0.14 of them; WBJ4 saw far too few changed motions. A hidden star on an orbit of about 6 to 100 years bends the path of the star we see. Gaia DR4 gives every single visit, so the bend can be looked for directly.

**New here:** the visit-by-visit positions. They were fetched in December for DR4EA1 and never read. **Not new:** the pairs and their speeds.
**On the decision.** On 5 December Carl decided against an early look at an unfinished fetch. Carl started this search on 24 December; I take that as the new decision that reading needed. DR4EA1's own rules and lines stay as they are; its 250 pc run was already "information only", and from now on its pair stars have been looked at.

## Data

`real_research/data/widebinaries/dr4ea1/raw`: 14,211 stars of our near pairs, **both stars of 7,105 of the 7,386 pairs** (`U_main`), 49 to 128 visits each. Left out are 281 pairs whose files were never delivered (the last in order of star number). **DR4EA1's control stars and field stars are not here** (the fetch stopped on 9 December, disk). This lane does without: chance comes from each star's own scatter, comparison from slow twins, and the two stars of a pair, seen at the same times, check each other.
Known beforehand: times, scan angles, stated errors. **No position has been read;** `wbm15_split.py` locked them in a file of their own.

## The finder (`wbm15_find.py`)

One visit = weighted mean of the AF1 to AF9 positions Gaia's own solution used. Per star, paths with 5 numbers (straight), 7 (steady bend), 9 (changing bend). Extra error per visit from the star's own scatter around the 9-number path. D = fall of chi square from 5 to 7 numbers, as a chi square of 2 freedoms, divided by its middle in ten bins of brightness (so typical noise gives the right middle).
**A star bends if D > 13.8** (1 in 1,000 by chance). **Firm:** also D > 9.2 with any one block of visits left out. A pair bends if either star does.
**Chance:** left-overs of the 9-number path with random signs, block by block. On fake positions (`wbm15_find_fake.out`): smooth noise 0.0010 of stars pass; rough noise (shared by neighbouring visits, fat tails) 0.0018, the sign turns say 0.0026. Planted bends come back at 1.01 of their size.

## Gates, looked at before any bend of a star is counted

- G1: the straight path gives back Gaia's own motions: middle difference below half an error.
- G2: the noise factor lies between 0.8 and 3 in all ten bins; sign turns say at most 0.005 of stars.
- G3: bends of the two stars of a pair are not alike: mean product within 3 errors of 0. If they are alike, the shared part (mean of the two bends of a pair, by brightness bin and sky) is reported and every word needs to hold for pairs above 1.5 times the line too.
- G4, after the count: bends are real if they foretell the change of motion between DR3 and DR4 (WBJ4's numbers): slope of measured on foretold change 1 +- 0.25 for firm stars.
If G1 or G2 fails, there is no word.

## What to expect (`wbm15_plan.out`; made-up skies, hidden stars followed over the real visits)

| made-up near pairs | hide a star | bends 13.8 to 30, pairs | slow pairs that bend | **fast pairs that bend** |
|---|---|---|---|---|
| no hidden stars, Newton or the law | 0 | 15 | 0.002 | **0.00** |
| record's mix (C) | 0.24 | 146 | 0.012 to 0.060 | **0.13 to 0.47** |
| only over 30 years | 0.11 | 66 | 0.005 to 0.011 | **0.12 to 0.37** |
| fewer unseen (LO) / more (HI) | 0.15 / 0.46 | 102 / 271 | 0.01 to 0.04 / 0.03 to 0.12 | 0.13 to 0.47 / 0.14 to 0.49 |

The range: Gaia's own lists of bent paths and orbits took pairs out of the catalogue beforehand. Where that cut bites is not known (at D = 30 for the low numbers, nowhere for the high ones), but the count at 13.8 to 30 hardly depends on it, nor does this: **of the pairs that truly bend, 0.26 are fast in the mix, 0.48 if only slow orbits hide.**

## A. How many bend?

Pairs with D of 13.8 to 30, chance taken off, over the same number in the made-up skies = F (record's mix = 1). Made-up bends get the real noise. The whole ladder of D (20, 30, 50, 100, 200, more) fits where the catalogue's own cut bites (line L of 30, 50, 100, 200 or none, and the share c it takes out).
Error of F: counting, a third of the chance count, and 0.15 for the mix.
**FEWER** (F + 3 errors below 1), **MORE** (F - 3 errors above 1), **AS MANY** (within 2 errors of 1), else **CANNOT TELL**.

## B. Do the fast pairs bend? (the point of the lane)

Fast: above 1.2 times circular. Twins: WBM6's 4 slow pairs (below 0.8) each, nearest in both brightnesses, distance, separation, mass. E = share of fast pairs that bend minus share of twins. Errors by resampling fast pairs with their twins.
**SEEN:** E at least 4 errors above 0, for bends and for firm bends. **NOT SEEN:** E below 2 errors **and** at least 3 errors below what the mix foretells with its fitted cut. Else **CANNOT TELL**.
**How much of the excess of fast pairs do they carry?** H = (fast pairs that bend, twins' share off) x (fast pairs made by hidden stars per such pair in the made-up skies with the fitted cut) / (fast pairs minus Newton's 31). Its error holds counting, the fit of the cut, and the difference between the four mixes.
**MOST** (H - 2 errors above 0.5), **A PART** (H + 2 errors below 0.5 but SEEN), else **HOW MUCH CANNOT BE TOLD**.

Rows, FRAGILE if one changes a word: firm bends only; line at 20; change of bend also counted; fast from 1.4; both RUWE below 1.1; G brighter than 15; stars with a neighbour within 5 arcsec or two-peaked visits left out; twins drawn from all pairs below 1.0.

## C. The fast pairs without a sign

WBM6's clean fast pairs: share that bend against clean slow twins; and how many fast pairs are left with no sign at all, against Newton and the law. Shown, no word.

## D. The reading of the boost without the bending pairs

How far the weak pairs' middle speed moves against the strong pairs' when bending pairs go, real and made up, in units of the law's boost, each footing. Shown, no vote. Foretold to be small: most hidden stars bend too little to be seen.

## What this cannot show

Hidden stars beyond about 100 years, and those of a few years that leave no steady bend, stay unseen, so the pairs left over are not proven clean. Only near pairs. One sort of light trouble (a half-resolved star whose image changes with the scan angle) could bend a path without an orbit; G4 and the row on neighbours are the guard.

## Order

This file alone. Then gates, A, B, C, D, each read once. A second program is written blind from this file, with its own reader and its own finder. The control stars, if fetched later, check the false-alarm rate and the catalogue's cut; they get their own rules.

## Guess

A: FEWER, F about 0.4. B: SEEN, about 0.2 of the fast pairs bend; H 0.6, MOST or HOW MUCH CANNOT BE TOLD.
