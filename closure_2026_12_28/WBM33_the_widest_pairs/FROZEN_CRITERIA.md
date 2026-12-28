# WBM33 rules: the widest pairs, 30 to 60 thousand au

Written 2026-12-28, committed before any motion of these pairs was looked at. **Information only: adopts nothing, moves no gate word; the registered label stays UNDECIDED.** kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled. "The law" is the form without form B's screening; form B predicts Newton for wide pairs, so Newton is no win for it.

## 1. Why

No reading of ours went past 30 thousand au. The reasons given then were strangers, tides and orbits that did not reach so far. Beyond it every pair pulls with about 0.06 a0, so the law adds nearly its full boost: speeds squared 1.35 (canonical) or 1.42 (alt) times Newton's for every pair, not for a tenth of them. And the orbits are so slow (0.2 km/s) that a hidden star kicks a pair far out of the range of bound orbits: most such pairs are gone, and the rest lie as an almost even floor that the pairs themselves show.

## 2. The pairs (`wbm33_table.py`, `wbm33_table.out`)

Gaia DR4 pairs of the finder, 30 to 60 thousand au, with no other partner out to 206 thousand au; RUWE under 1.10 and one image, parallax over error 20, under 550 pc, parallaxes that agree, 10 degrees from the plane, dust under 0.5 mag, ordinary stars (M_G 3.5 to 11.1, no white dwarf, no giant), not in Gaia's lists of double stars, no star in any pair a reading of ours has used, line-of-sight speeds that agree, error of the motion under 0.15 of the circular speed: **772 pairs.** Middle: 289 pc, 39 thousand au, 1.57 suns, error 0.077, pull 0.062 a0. Within them the pull hardly changes, so there is no strong pair to set the scale: masses come from outside.

**Strangers** (`wbm33_chance.out`): of about 10,500 stars at a like distance 200 to 600 thousand au from the same stars 2 move alike within the pair's own limit. Scaled by area that is under one pair in 772. Told to the fit: 1 +- 2, not under 0.

## 3. The reading (`wbm33_lib.py`, `wbm33_read.py`)

For each pair five kinds of made-up motion with its own distance, errors, masses and the finder's own limit on speed: bound under Newton, bound under the law (WBM18's exact orbits), both with a hidden star (WBM20's census, WBM21 A1's cuts), and strangers (even over the finder's circle). The tables are smoothed over the pairs.

- **MAIN:** the spread over 33 cells, 11 steps of speed over the circular one and 3 of direction (30 degrees each, from the line between the stars). Free: beta, the share of the law's boost (0 Newton, 1 the law). Told from outside with errors: stretch of the orbits alpha = 1.0 +- 0.35 (0 even, 1 thermal; the directions sharpen it); odds of a hidden star = census x exp(-0.95 +- 0.6), their run with RUWE, distance and brightness as WBM21 A1 found it; strangers.
- **SUM:** WBM18's sum of pairs under 1.7 times circular, which knows no orbit shapes, with the number of faster pairs telling the hidden stars. A check, and a row.

**Error**, in quadrature: scatter on 50 made-up skies a truth, or the fit's own if larger; half the difference between few and many close companions, shorter and longer orbits, heavy and light ones, stability limits; steeper and flatter sizes (a^-1.99 -+ 0.30) and their end at 120 or 1,000 thousand au; errors squared times 1.00 and 1.34; masses 3 per cent up and down; half the range over three ways to use the signs; the largest miss on known answers; 0.05 for the form.

**Checks:** G1 known answers within 0.15. G2 the fit describes speeds and directions (chance over 0.003). G3 MAIN and SUM agree (2.5 times the scatter of their difference on made-up skies). G4 near and far half agree (2.5 errors). G5 RUWE under and over 1.05 agree (3; the second group is small, and on one of four rehearsals it lay 2.8 off). G6 heavy and light half agree (2.5). G7 stretch within 0.7 of 1.0, log odds of hidden stars within 1.2 of -0.95. **A failed check: CANNOT TELL.**

**Words** (WBM1's): FAVOURS (within 2 errors of one, 3 or more from the other, on both footings), LEANS (2 to 3), CANNOT TELL; no more than LEANS if the two laws lie under 3.5 errors apart; FRAGILE if a row differs. Rows: SUM; nine kinds of hidden stars; four laws of sizes; errors squared; masses 6 per cent up and down; stretch 0.84, 1.17, free; signs dropped or held loosely; number of hidden stars free; no and ten strangers; near, far; RUWE under and over 1.05; heavy, light; error under 0.08; under and over 40 thousand au.

**The word is quoted as ours only if a second program, written blind from this page, agrees.** One is owed whatever the word is, so that asking for it tells nothing.

## 4. Made-up skies (`known_*.out`, `bias_can_*.out`, `rehearsal_*.out`)

Newton comes back as 0.07 / 0.05, the law as 0.93 / 0.95 (canonical / alt); one sky scatters by 0.12 to 0.14. SUM: -0.01 / 0.01 and 0.95 / 1.00, scatter 0.16 to 0.24. Skies made with heavy or light hidden stars, twice or half as many, rounder or longer orbits, steeper sizes, masses 6 per cent off or eight strangers move the answer by 0.17 at most. Four whole rehearsals: two skies with Newton gave FAVOURS NEWTON (one FRAGILE), two with the law FAVOURS THE BOOST, FRAGILE; the two laws lay 4.1 to 5.8 errors apart. So the reading can go either way.

## 5. With our other numbers

Fixed now: if all checks pass, this number, WBM32 (0.01 +- 0.27 / 0.01 +- 0.23, scatter 0.18 / 0.17) and the older line (0.30 +- 0.25 / 0.24 +- 0.22, scatter 0.11 / 0.11) are joined with weights 1/error^2; the scatters are independent, all other parts count as fully shared. Shown, without a word of its own.

## 6. What it cannot see

A fault of the masses by more than a few per cent (a boost of 1.35 in speed squared is the same as 35 per cent more mass). Tides of the Galaxy, about 1 to 2 per cent of the pull here, and passing stars are left out. Pairs in the making or coming apart are taken as settled.

## 7. Seen before writing this

Places, distances, brightness, errors, masses, counts by separation, and the number of stars around. No speed, no direction of motion, of any of the 772. Two faults were mended on made-up skies: tables from too few draws squeezed the answers (0.17 and 0.76), and the direction of motion was added so that the stretch is measured rather than assumed.

**My guess:** 0.15 +- 0.2; FAVOURS NEWTON 0.5, LEANS NEWTON 0.2, CANNOT TELL 0.25, the boost 0.05.
