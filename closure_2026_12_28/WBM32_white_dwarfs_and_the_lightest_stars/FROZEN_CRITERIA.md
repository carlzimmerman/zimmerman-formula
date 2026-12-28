# WBM32: wide pairs never used before, with a white dwarf or a very light star

Written 2026-12-28, committed before any speed of these pairs was looked at. **Information only: adopts nothing, moves no gate word; the registered label stays UNDECIDED.** kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled. "The law" is the form without form B's screening; form B predicts Newton for wide pairs, so Newton is no win for it.

## 1. Why

Our best reading (WBM21 A1: 0.26 +- 0.29 canonical, 0.21 +- 0.25 alt of the law's boost, LEANS NEWTON, FRAGILE) has two weak places. It was made after the fact on pairs read many times, and most of its error is the number and weight of stars Gaia does not show. Every reading of ours threw out two kinds of pairs because our mass relation does not reach them:

- **W, pairs with a white dwarf.** A white dwarf can hardly hide an ordinary companion: the companion would outshine it and it would no longer look like a white dwarf. So such a pair has one star that can hide something, not two.
- **L, pairs with a star of M_G over 11.1** (under about 0.29 suns), the other star ordinary or very light too.

Their masses are less sure, but both kinds have many close pairs (over 6 a0) in which Newton and the law agree. Those set the scale of the masses.

## 2. The pairs (`wbm32_table.py`, `wbm32_table.out`)

Gaia DR4 pairs of the finder, 0.3 to 30 thousand au, 4 arcsec or more apart, RUWE under 1.10 and one image for both, parallax over error 20, under 550 pc, 10 degrees from the plane, dust under 0.5 mag, not in Gaia's lists of double stars, no giant, line-of-sight speeds that agree or are harmless, each star in one pair, **no star in any pair a reading of ours has used** (230,790 stars), error of the motion under 0.15 of the circular speed: **11,470 pairs, 2,140 W and 9,330 L; under a0 543 canonical, 636 alt.**

Masses: very light stars by WBM17's relation; white dwarfs from their size (fainter than the middle white dwarf of their colour = smaller = heavier; the middle one is 0.60 suns), kept from 0.45 to 1.25, since lighter ones look like two. Sizes of the orbits come from the separations alone: L as ordinary pairs (chi2 1.8 for 3); W not (13.7 for 3), as expected of stars that have lost half their weight. Each group has its own tables.

## 3. Part 1: do pairs with a white dwarf have fewer too fast ones? (`wbm32_fast.py`)

Our readings rest on the belief that pairs too fast to be bound hide a close star. If so, a pair with one star that can hide something has about half as many as a pair with two. If the fast pairs have another cause (gravity, errors, chance), it has as many.

- Strong pairs only (over 6 a0), under 300 pc, error under 0.10, **no cut on any sign of a companion**. 1,396 of a white dwarf and an ordinary star; 498 of a white dwarf with another or with a very light star.
- Each is set against its 12 most alike ordinary pairs (distance, separation, brightness of the ordinary star), with its own larger error put on their speeds. Too fast: over 1.3 times circular, after scaling to the same middle speed.
- Foretold from ordinary pairs alone (`wbm32_fast_power.out`): 72 +- 5 if white dwarfs hide as many stars as others, 37 if only the ordinary star can.
- Words: **THE FAST PAIRS GO WITH THE HIDDEN STARS** if the count is 3 or more errors under the twins' and within 2.5 of half; **THEY DO NOT** if it is less than 2 under and 3 or more over half; else **CANNOT TELL**. The 498 have no vote. Rows: from 1.2, 1.5, 1.7; RUWE under 1.4, 1.1; near, far; close, wide.

## 4. Part 2: Newton or the law? (`wbm32_lib.py`, `wbm32_read.py`)

WBM21 A1's sum, which needs no orbit shapes, its census of companions and its fit, with one share beta of the law's boost for both groups. Each group has its own scale and slope of the masses and its own number of hidden stars. White dwarfs hide none. What the set is too small to hold is told from A1: how the odds of a hidden star run with RUWE, distance and brightness (A1's values and errors), middle odds over the census exp(-0.95 +- 0.6), run with separation 0 +- 0.08, slope of the masses 0 +- 0.15. RUWE and brightness are those of the stars that can hide one.

**Error**, in quadrature: scatter on 60 made-up skies a truth, or the fit's own if larger; half the difference between few and many close companions (KEEP 0.10, 0.40), shorter and longer orbits, heavy and light ones, stability limits, steeper and flatter sizes, errors squared times 1.68 and 1.00, cuts at 1.5 and 2.0; half the range over orbit shapes and over three ways to use the signs; the largest miss on known answers; 0.05 for the form.

**Checks:** G1 known answers within 0.15. G2 the fit describes the pairs (six bins of pull, two groups; chance over 0.003). G3 strong pairs do not care about their errors (2.5 errors). G4 near and far (150 pc) agree (2.5). G5 the two groups agree (2.5). G6 strong pairs alike in thirds of RUWE, brightness, distance, mass (3). G7 mass scales between 0.75 and 1.3. **A failed check: CANNOT TELL.**

**Words** (WBM1's): FAVOURS (within 2 errors of one, 3 or more from the other, on both footings), LEANS (2 to 3), CANNOT TELL; no more than LEANS if the two laws lie under 3.5 errors apart; FRAGILE if a voting row differs. Rows: all kinds of hidden stars, shapes, sizes (also the ordinary ones), errors, cuts, signs dropped or held loosely, each group alone, error under 0.10, RUWE under 1.05 and 1.02, near, far, heavy, light, without 1 to 6 a0, under 15 thousand au, over 1 thousand au. Errors squared times 2.71 and white dwarfs that hide stars as others do: shown, no vote. A row with an impossible mass scale (outside 0.6 to 1.6): no vote.

**These are new pairs, so the word is new evidence, but it is quoted as ours only if a second program, written blind from this page, agrees.** One is owed if the word is not CANNOT TELL.

## 5. Made-up skies (`known_can.out`, `known_alt.out`)

Newton comes back as -0.01 / 0.01, the law as 1.04 / 1.02 (canonical / alt); one sky scatters by 0.18 / 0.17. Two whole rehearsals: a sky with Newton gave FAVOURS NEWTON, FRAGILE (3.7 / 3.4 errors from the law), a sky with the law gave LEANS TO THE BOOST, FRAGILE (3.5 / 5.0 errors from Newton). All checks met in both. So the reading can go either way.

## 6. With our older number

Fixed now. If all checks pass, the number of these pairs and the quoted line of the old ones (0.30 +- 0.25 / 0.24 +- 0.22, of which 0.11 / 0.11 is scatter) are joined with weights 1/error^2; the scatters are independent, all other parts count as fully shared. The joined number is shown and has no word of its own.

## 7. Seen before writing this

Counts, places, brightness, colours and errors of the new pairs; speeds of ordinary pairs (read many times); made-up skies. In a first try the twins of part 1 were matched on Gaia's stated error as well; among bright stars a large error marks a hidden companion, and the twins came out fast three to four times too often. That was seen on ordinary pairs alone and mended.

## 8. What can still fool it

Masses of very light stars that run with separation; a white dwarf that is two; brown dwarfs, which nobody sees; colour-dependent faults of Gaia's motions between a blue and a red star; the census made on heavier stars; same telescope, orbit theory and census as before.

## 9. My guess

Part 1: they go with the hidden stars (0.65), cannot tell (0.3). Part 2: 0.25 +- 0.3: LEANS NEWTON (0.35), CANNOT TELL (0.4), FAVOURS NEWTON (0.15), to the boost (0.1).
