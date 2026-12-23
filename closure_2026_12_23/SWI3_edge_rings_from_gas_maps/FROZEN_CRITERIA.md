# SWI3 frozen criteria: were the edges of gas-rich discs read too slow?

Written 2026-12-23, committed alone, before any edge speed is measured on a real gas map. **Information only: adopts nothing, moves no gate word, changes no word of SWI2.** kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled.

## 1. Question

SWI2 says THE LAW BREAKS (on ordinary matter alone, FRAGILE): the law misses the edges of gas-rich discs. Its closest way out: edge rings that do not show the pull. If the edge speeds of gas-rich discs were read too slow, by a lean of 0.013 dex per factor ten in gas share (alt 0.018), the word falls to STRAINED; at 0.024 (alt 0.030) to CANNOT TELL (SWI2, blind program). Here the edges are measured again, on public gas maps.

## 2. What was seen before

Maps, beams, coverage, size of the leftover speeds of flat and bent fits, inclinations of the fits. No edge number, bend or side of a real galaxy was printed or looked at.

## 3. Galaxies

SWI2's galaxies with a public velocity map, inclination below 80 degrees at the start: 13 of SPARC (HALOGAS NGC 1003, 2403, 3198, 4559, 5055, 5585, its deeper maps of about 35 arcsec; THINGS NGC 2841, 2903, 2976, 3521, 6946, 7331, 7793) and the 23 of 32 WALLABY galaxies whose last ring lies at least 2.5 beams out. **36 galaxies.** Edge-on NGC 891 and UGC 4278 are left out. For SPARC's curves of these galaxies the papers cited are older ones, none from these two surveys. WALLABY's curves come from the same data as its maps, with flat discs, so there only the reading is tested, not the data.

## 4. The edge number d

The velocity map (gas-weighted mean speed) is fitted out to the last ring of the curve used in SWI2. Free: centre, inclination (held to the published one by 5 degrees), direction, central speed; a bend of the outer half in tilt (held by 8 degrees) and in direction (10 degrees), both growing evenly from half the last radius; one factor on the whole published curve; and **one factor on its outer half, growing evenly from nothing at half the last radius to 10^d at the last ring.** The beam is allowed for with the map's own gas as weight. d above zero: the published edge was read too slow against the inside. Best of three starts.

**Lean L:** robust slope of d on SWI2's gas share, own level for SPARC and WALLABY, one slope with mass, weights 1 / (scatter^2 + 0.015^2) with each galaxy's scatter on made-up maps (24 runs, no planted lean). False lean taken off, then divided by the share of a planted lean that comes back on made-up maps (`swi3.py power`). Error: 300 redraws of the galaxies or the scatter of one made-up sample, the larger, joined with the error of the false lean.

## 5. Words, per footing

- **THE EDGES READ TRUE:** L + 2 errors is below 0.024 (alt 0.030). A fault big enough to turn SWI2's word into CANNOT TELL is shut out for these galaxies.
- **THE EDGES READ TOO SLOW:** L is more than 2 errors above zero and at least 0.013 (alt 0.018).
- **MISREAD EDGES ARE NOT THE WHOLE TREND:** not one of the two above, but L + 2 errors is below 0.045 (alt 0.051), the size of SWI2's whole slope (first program). Misread edges could still soften its word.
- **CANNOT TELL:** anything else.

FRAGILE if a voting row gives another word (rows named). Voting: r2, r7 to r11, which keep every galaxy. The others lose galaxies or change the meaning and are shown only. All rows use the main fit's false lean and share. Given beside it, no word: SWI2's slope with L added and both errors joined.

## 6. Rows

r1 flat discs; r2 bends held half as tightly; r3 fault only near the last ring (ramp to the fourth power); r4 SPARC alone; r5 WALLABY alone; r6 fitted tilts 40 to 72 degrees; r7 no slope with mass; r8 THINGS for HALOGAS where both exist; r9, r10 one side of the disc alone; r11 every galaxy alike; r12 at least 4 beams to the last ring.

## 7. Controls

1. Made-up maps on the real gas maps, speeds wandering by 5 km/s, sides unequal by 4 per cent, bends of 6 and 8 degrees at random, the published curve wrong by its own errors: the planted lean comes back by at least 0.6 (seen: 0.89 for a wrong speed, 0.83 for a missed bend, but only 0.41 for a fault in the last ring alone, so such a fault would be read at under half its size); the false lean (seen: +0.011) is taken off. 2. `swi3_cube.py`: whole made-up WALLABY cubes from clouds of gas, thick disc, noise and mask: middle d within 0.02 of zero, planted lean back by at least 0.6 (seen: within 0.009, and 0.86, three pairs). 3. `word mutate`: a lean planted into the real edge numbers is gone when the gas shares are shuffled, exit 1. If one fails: CANNOT TELL.

## 8. Strength, worked out before (`swi3_power.out`)

Error of L about 0.021, or 0.028 if the published curves scatter by 0.03 dex more than their errors say. This is weaker than hoped: the gas of real discs wanders by some km/s, and WALLABY's maps are few beams wide. The weights and the third word were chosen on made-up maps for this reason, before any real edge was measured.

| truth | canonical | alt |
|---|---|---|
| edges read true (L = 0) | TRUE 13 to 20 per cent, NOT THE WHOLE TREND 22 to 38, TOO SLOW 2, CANNOT TELL 40 to 63 | 17 to 29, 26 to 39, 2, 30 to 55 |
| the fault that gives SWI2 CANNOT TELL (0.024, 0.030) | TOO SLOW 12 to 20, TRUE 2, CANNOT TELL 64 to 77 | 17 to 29, 2, 54 to 72 |
| edges are the whole trend (0.045, 0.051) | TOO SLOW 34 to 56, CANNOT TELL 42 to 64 | 42 to 67, 30 to 56 |

## 9. Second program

Only if the first program gives a word other than CANNOT TELL on some footing: another agent, from this page and the maps, own code. If the words differ, the one that claims less stands, in the order TRUE or TOO SLOW, NOT THE WHOLE TREND, CANNOT TELL; TRUE against TOO SLOW gives CANNOT TELL.

## 10. What the endings mean

- **TRUE** shuts out only the big fault, and only what a velocity map can show: bent edges, wrong centres, wrong sides, blur. **An edge that turns slower than its orbit speed evenly all round looks the same on a map and is not tested.** SWI2 stays FRAGILE.
- **TOO SLOW:** SWI2's word would have to be read with L taken off, and its lane reopened with new edges.
- **NOT THE WHOLE TREND:** the trend is not made by misread edges alone. SWI2's word can still be softened by them.
- **CANNOT TELL:** the way out stays open as SWI2 left it.
- 36 galaxies stand for 282. 106 SPARC and all Apertif galaxies have no public map. No ending moves a gate. That is Carl's decision.
