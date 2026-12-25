# WBM16 rules, fixed before any comparison star is read: how often does noise bend a path, what did Gaia's lists take away, and how much of our fast pairs is then left to hidden stars?

2026-12-25. **Information only: adopts nothing, moves no gate word; the registered label stays UNDECIDED.** kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled. Form B predicts Newton for wide pairs, so neither Newton nor hidden stars is a win for it. **WBM15's words stay as they are;** this lane gives its own.

## Why

WBM15 looked for bent paths in 7,105 near pairs. Fast pairs bend 8 to 10 times as often as slow ones, but three things stayed open, and all three hang on stars it did not have:
1. Its two programs disagree on how many bends are chance: 46 pairs or 32.
2. Gaia's own lists of doubles had taken bending stars out of our catalogue beforehand. How, was fitted, and badly.
3. So the share H of the extra fast pairs that hidden stars carry was 0.38 +- 0.10 in one program and 0.53 +- 0.13 in the other.

## The stars (`wbm16_who.out`: star numbers, lists, brightness, speeds already read)

| group | stars | what for |
|---|---|---|
| **field** | 20,000 drawn at random (seed fixed on 3 December): 25 to 250 pc, G below 17, in none of our candidate pairs, RUWE below 1.4 and at most 2 two-peaked, like our pairs, **but never cleaned with Gaia's lists** | chance; the lists; ordinary hidden stars |
| **controls** | 5,109 known or likely doubles | teachers: how do listed stars bend? |
| **gone pairs** | **482** near pairs that Gaia's lists took out (107 of their stars have an acceleration, 187 an orbit seen in positions, 146 one from speeds or eclipses) | put back into the count |
| **late** | both stars of the 281 near pairs that were missing in WBM15 | shown only |

- WBM15 spoke of 560 gone pairs. 78 of them are on no list of Gaia; they fell to the random draw in our own cut on speed errors and are left out here.
- The field: 95 stars have an acceleration, 189 a short orbit seen in positions, 74 one from speeds or eclipses. Gaia's smaller lists are on disk for stars of pairs only.
- **Teachers:** controls inside our cuts on image quality, G below 17, not picked only for a changed motion, each star once, together with the field's listed stars: 205 + 95 accelerations, 375 + 189 orbits seen in positions, 15 + 74 from speeds or eclipses.
- **Weights** make the field look like the stars of our pairs in brightness, distance and colour (worth 17,570 stars). Used wherever field and pairs are compared.
- Speeds of gone pairs are multiplied by 0.986, the middle ratio of our formula to the release's on 7,334 common pairs.

**Known beforehand:** all of WBM15; the speeds of all pairs; how many stars are on which list (accelerations on the main list: field 5.0 +- 0.5 per thousand, our stars before the lists 5.1; orbits from speeds or eclipses 5.2 +- 0.6 against 9.2). **Not known:** any position of a field star, control or late pair. The fetch only counts rows.

## When

**One reading, after the fetch says DONE.** Nothing is opened before, not even a part. If the fetch ends short for good, nothing is read until Carl decides.
The programs are written first and tried on made-up positions and on WBM15's stars, which have been read.

## Tools, taken over

Visits, finder, D, "firm", fast (above 1.2 times circular), slow (below 0.8), twins: as in WBM15's rules. **A star bends if D > 13.8.** First program: `wbm15_find.py`. The ten bins of brightness and their noise factors come from field stars on no list; pair stars keep WBM15's.
Steps of D: 13.8, 20, 30, 50, 100, 200 and above.
Skies: those of WBM15's second program (the first one's are wrong for strong bends), **made again with the link between bend and image number (RUWE) fitted on the field**, listed stars included. The old link is already known to be too weak: middle RUWE of real stars with D of 30 to 50 and 50 to 100 is 1.19 and 1.21, in the skies 1.09 and 1.18.

## Gates

- **G1:** straight paths give back Gaia's own motions: middle difference below half an error (field).
- **G2:** noise factor between 0.8 and 3 in all ten bins.
- **G3:** the finder finds what Gaia found: at least 0.70 of the 205 teacher controls with an acceleration bend.
- **G4:** new skies against the field, listed stars included: middle RUWE within 0.05 at D of 30 to 50 and of 50 to 100.
- **G5:** known answers: made-up positions with a chance of 0.0010 and 0.0035 per star and planted real bends give the planted chance back within 2 errors.

If G1 or G2 fails there is no word at all; if G5, none in part 1; if G3, none in 3. If G4 fails, the numbers of part 4 are printed under the line "the skies do not fit the stars".

## 1. How often does noise alone bend a path? (word)

Field stars on neither kind of list. Blocks of visits (less than 4 days apart) go in turn to halves A and B. Each half gets its own path of 7 numbers, with the errors per visit (stated and extra) of the whole star. D of a half: fall of chi square from 5 to 7 numbers, turned as for whole stars with the whole star's freedoms, divided by its middle in the ten bins (both halves together).
A case: a half with D > 13.8. For each case z = (the other half's bend along this one) / (this one). **Every case counts alike;** weighing by size, as WBM15 did, counts strong bends too much. Chance gives 0, a real bend k.
**Chance cases c = sum over the steps of n (1 - mean z / k).** k by step from planted bends: the hidden stars of the record's mix, each step thinned to the share that is on no list (part 2). Error: cases drawn again (their number free, Poisson) and half of (1 - k).
**Two recipes** make whole-star positions without any hidden star, 50 times per star, which then go through the same halves: **TURNS** (left-overs of the 9-number path, signs turned block by block) and **MATCHED** (the same plus a random bend per star that brings the middle D of whole stars back to the real one).

**MATCHED HOLDS** / **TURNS HOLD:** that recipe within 2 errors of c, the other 3 or more away. **NEITHER:** both 3 or more away. Else **CANNOT TELL.** The size, c per half-star, is the real answer and is printed with its error.
Four made-up skies tried before this file: 83, 78, 100, 69 came back where 84, 83, 91, 69 were true, errors 10 to 12. WBM15's stars foretell 50 to 90 cases by chance here; its two recipes, if halves behave like whole stars, 90 and 145.
**The chance per star used in part 2:** TURNS' step by step, times c over what TURNS says on the halves.

## 2. What did Gaia's lists take away? (numbers)

By step of D, chance off: the share of bending field stars on the acceleration list, on a list of orbits, on neither. And of each list the share that bends. This takes the place of WBM15's fitted cut and shows whether its assumption held, that the lists hardly touch D of 13.8 to 30.

## 3. Do the stars of our pairs bend more often than ordinary stars? (word)

q = (bending stars per thousand among our pairs, before the lists) / (the same in the weighted field, listed stars included). Chance stays in on both sides: same finder, same noise.
Before the lists = the 14,210 stars read in WBM15 + the stars of the 482 gone pairs times 7,105 / 7,416, each with the chance to bend that its teachers show (same kind of list, same half of brightness, split at G 15.1). Stars on smaller lists only, and partners on no list, bend as often as field stars on no list.
Error: pairs, field stars and teachers drawn again together.
**MORE** (q - 3 errors above 1), **FEWER** (q + 3 errors below 1), **ALIKE** (within 2 errors of 1 and the error at most 0.2), else **CANNOT TELL.**
**About 0.4 of the field's side is known already** (its listed stars). Our pairs have about 17 per thousand. ALIKE comes out if field stars on no list bend in 7 to 16 per thousand; our kept pair stars show 8.

## 4. Fast pairs and hidden stars, with no fitted cut (numbers, no word)

What is already read leaves WBM15's words MOST and A PART no room, so none is given.
**H = B x R / (fast pairs - Newton's).** All before the lists: B = (share of fast pairs that bend - share of slow pairs that bend) x number of fast pairs; Newton's = 30.1 per 7,105 pairs; gone pairs as in part 3, a pair bends if either star does. R = fast pairs made by hidden stars per bending fast pair in the skies before any list: 2.86 in the old skies of the record's mix (3.19 only over 30 years, 2.61 fewer unseen, 3.18 more), read off the new ones again.
Error: pairs and teachers drawn again, the spread of the four mixes, half the step from old to new skies.
**Foretold: 0.47 to 0.57 +- 0.10.** The gain: it no longer hangs on a fitted cut.
**U, the most that orbits of 3 to 200 years can carry** = B x r / (the same excess), r = the largest number of fast pairs per bending fast pair in any span of such orbits: in the old skies 1.1 (3 to 10 years), 1.2 (to 30), 1.6 (to 100), 2.2 (to 150), 2.8 (to 200). Foretold: about 0.5.
**The rest is not shown to be free of hidden stars.** Orbits of 200 to 300 years make 4 fast pairs per bending one, 300 to 1,000 years 11, longer ones over 100: they hardly bend a path. Only sharp images find them.
**Also: the amount of strongly bending stars against the record's mix,** field stars with D > 30 over the same in the new skies, for each mix. Foretold for the record's mix: 0.6.

## Rows (FRAGILE if one changes a word)

- Part 1: brighter half, fainter half (G 15.1); visits that are two-peaked or blended left out; blocks of 10 days; line 9.2.
- Part 3: firm bends; line 20; D > 30; field without weights; brighter half, fainter half; two-peaked and blended visits left out; gone stars on smaller lists left out.
- Part 4, shown beside: line 20 and firm bends, each with its own R; the old skies; four twins instead of all slow pairs; only the 142 gone stars that were really fetched as teachers.

## Shown, no vote

- The 281 late pairs (6 fast): how many bend. Far too few to test anything.
- WBM15's part A once more, with the measured chance and the measured lists. Part 1 on WBM15's own stars.

## What this cannot show

- Slow hidden stars, beyond about 200 years. They can still make any number of fast pairs.
- Trouble in a star's image that lasts through all visits bends both halves alike. Part 1 then takes it for real, and c comes out low. It is in H too.
- What our own cuts on RUWE and two-peaked images took out rests on the skies (G4).
- Our pairs also passed cuts the field did not: a third star beside them, radial speeds that differ, a limit on speed. They took out some pairs with hidden stars, so q reads a little low. Field stars on Gaia's smaller lists cannot be marked; they count as on no list.
- R comes from made-up skies, and both programs draw their hidden stars from the same record: agreement on H is not independent proof.

## Order

This file alone. Then the programs, tried on made-up positions and on WBM15's stars. Then, after DONE, gates and parts 1 to 4, each read once. A second program is written blind from this file and WBM15's rules, with its own finder and its own way to put the lists back; a word is joint only if both give it. DR4EA1's own rules, which use the same field stars, are untouched, and its driver is not started.

## Guess

1: c nearer to MATCHED or below it; CANNOT TELL or MATCHED HOLDS. 2: the lists take nearly all above 50, a third at 20 to 30, almost none below. 3: ALIKE, q about 1.05. 4: H 0.5 +- 0.1, U 0.5.
