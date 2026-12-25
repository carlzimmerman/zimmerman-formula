# WBM14 rules, fixed before any reading: why are the strong pairs most like the widest ones slow?

2026-12-24. **Information only: adopts nothing, moves no gate word; the registered label stays UNDECIDED.** kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled. The pairs are those of WBM2 to WBM13: whatever comes out is **no new evidence** for or against a boost. Form B predicts Newton for wide pairs, so Newton is no win for it.

## Why

Weak pairs: pull below a0. Strong pairs: above 4 a0, where Newton and the law nearly agree. Partners: the 3 strong pairs most like each weak pair in seven properties (brightness and colour of both stars, distance, error of motion, RUWE).

Our two readings of the weak pairs disagree because **the partners are slower against made-up Newton skies than strong pairs as a whole** (T). WBM13, double-looking pairs left out: near +0.007, far -0.036, never-used -0.047 in ln speed, each +- 0.012 to 0.014 (canonical). Joined about -0.032.

If the slowness belongs to that kind of star, the weak pairs share it, and the comparison with partners is right to take it off. If it is luck, the fit is right.

**Known beforehand.** WBM10 asked this of the old lists, with hidden stars placed without colours and the double-looking pairs left in: KIND, but at 2.4 errors only, FRAGILE. WBM9 and WBM13 found no single property behind it. WBM13's row with both RUWE below 1.05 kept the gap (0.42 / 0.36). All speeds of strong pairs have been read many times.
**Never read:** the partners' kind among the never-used middle and close pairs, and among any pairs with the double-looking ones out.

## Found before this file, no speed read

- **The partners lack the odd ones** (`wbm14_who.out`). Against all strong pairs they hold fewer stars with RUWE above 1.1 or a motion error 20 per cent above what their brightness gives (0.13 to 0.17 spreads fewer in all lists), fewer stars far from the middle colour (0.3 to 0.5 spreads in the squares). In the far and never-used lists, the two with a gap, the weak pairs hold more disturbed stars than their partners (0.05 to 0.10 spreads); in the near list, without a gap, they do not.
- **Colours of close pairs are blended below about 4 arcsec** (`wbm14_doubles.out`): only close pairs 4 arcsec and more apart are used.
- **A slowness of kind planted in all lists comes back** in the middle and close pairs at 0.83 to 1.04 of its size, for five of six kinds; "distance times error" does not, but makes almost no slowness anywhere (`wbm14_kind_plant.out`).

## A. Do other pairs of that kind show it?

Pools that never served as partners: **middle** (wide lists, 1 to 4 a0) and **close** (0.3 to 2 thousand au, 4 arcsec and more). Double-looking pairs out everywhere. In each pool: the 3 most alike to each weak pair, minus the pool balanced to the mix of all strong pairs. Speeds against WBM13's skies `main`, made here for the close lists too. Lists joined with the errors of T; middle and close with their own. Errors: scatter over 96 skies or over 200 resamplings, the larger. Expected errors: T 0.007, I 0.008. So KIND comes in about 8 of 10 cases if it is true, LUCK in about 7 of 10, and neither in place of the other (tested on made-up speeds, `FAKE` in `wbm14_kind.py`).

- **KIND:** I 3 or more errors below 0 and within 2.5 errors of T. **IN PART:** I 3 or more errors below 0, but T larger by 2.5 or more. **LUCK:** I within 2 errors of 0 and 2.5 or more from T. **CANNOT TELL:** else. Both footings needed.
- Rows: middle alone; close alone; far and never-used alone; old lists alone; never-used alone; double-looking pairs left in; both RUWE below 1.05; both stars beyond MG 4. **FRAGILE** if a row gives another word.

## B. Is it the disturbed stars?

Our skies place hidden stars by colour, but without asking each star's RUWE. New skies (`wbm14_ruwe.py`, 64 of each law) ask both: a clean star may hide only what leaves it clean, a disturbed one probably hides something. That lowers the share of pairs with a hidden star from 0.34 / 0.37 / 0.40 to 0.29 / 0.32 / 0.38 (near / far / never-used).
**Foretold from made-up skies alone** (`wbm14_foretell.out`): the partners look slower by 0.0076 / 0.0069, and a gap of 0.10 / 0.07 opens by itself. **That is a quarter of what the real pairs show.** So the disturbed stars can be a part of it, not the whole, if our model of how hidden stars disturb the image is right.
Reading: the gap and both readings of the real pairs with these skies. Words of WBM13: **IT IS THERE** (2.5 or more errors above 0 on both footings), **IT IS NOT THERE** (less than 1 from 0 on both), else **CANNOT TELL**.

## C. What do the other pairs teach?

Middle and close pairs (23,565 / 24,482; no strong and no weak pair) teach how speed goes with 26 features in eight groups: brightness and colour; distance; error and image quality; place in the sky; angle apart; mass ratio; motion across the sky; clash of the two stars' distances. A middle-line fit, one level per pool and list. What it teaches is taken off the strong pairs; the slowness that goes with it is what the group explains. Planted effects come back within 0.001 (`wbm14_plant_canonical.out`).

- **NAMED:** one group explains half of T or more, with 3 or more errors, on both footings. **SEVERAL TOGETHER:** only all groups together do. **NOT NAMED:** all together are within 2 errors of 0, or explain less than a quarter. **CANNOT TELL:** else.

## D. Do the readings agree once the kind is taken off?

What C taught is taken off the weak, middle and strong pairs, and both readings are made again; every made-up sky goes through the same steps. Words of B for the gap. For each reading **FAVOURS** (3) or **LEANS** (2 errors from one side, less than 2 from the other), as in WBM13, registered systematic errors in.
**What D can do** (`wbm14_words_try.out`): made-up Newton skies come back at 0.00 and the law's at 1.00 by both readings; the error of the gap grows from 0.12 / 0.08 to 0.18 / 0.13, because teaching has its own error. Without any gap, IT IS NOT THERE comes in about 6 of 10 skies. A gap of 0.4 left whole would be missed by the letter about half the time; so the change of the gap is given beside the word.
Rows for C and D: taught by middle pairs alone; by close pairs alone; both stars beyond MG 4; double-looking pairs left in.

**The lane's word on the weak pairs:** the fit's word after D if the gap IS NOT THERE and both readings give the same word; else **CANNOT TELL**. It replaces nothing: same pairs, one set of orbit shapes (published ones add 0.3 to 0.4 to both readings).

## Shown, no vote

The speed of the partners' kind at four pulls (close, strong, middle, weak) against skies of Newton and of the law.

## Order

This file is committed alone. Then A, B, C, D, each read once. A second program is written blind from this file by a separate agent, with its own matching and its own way of learning, before it sees any result.

## Guess

A: KIND or CANNOT TELL, I about -0.02. B: IT IS THERE, a little smaller. C: SEVERAL TOGETHER or CANNOT TELL. D: gap 0.2, CANNOT TELL.
