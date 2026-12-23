# LHL2 review: SOUND WITH CHANGES. The program and word A stand; claims 1 to 3 of RESULT.md are each stronger than the numbers

2026-12-23. Own code in this folder (`rv_*`); the lane's own statistic only where said so. All of it was done after the words were known and has no vote. Pairs of numbers are canonical / alt.

## 1. The program

**No error found that changes a number or a word.** Written anew: crowds, rings, classes, box edges, the Hubble term, the move of lost galaxies.

| | lane | here |
|---|---|---|
| DESI companions, all 16 cells | 20,711 in the voting classes | the same in every cell |
| spread 50 to 100 kpc, N 2 / 3 to 4 / 5 to 8: DESI | 274, 342, 401 | 274, 342, 401 km/s |
| the box, t 0; t 1 | 270, 315, 376; 294, 349, 412 | 270, 314, 376; 296, 345, 413 |
| t of the real sky | 0.49 (0.26 to 0.77), blind 0.19 | 0.37 +- 0.28 (spread below 1,000 km/s); 0.60 +- 0.34 (width that holds 68 per cent) |
| W1 at t 0.49, main number | 2.42 / 3.18 | 2.42 / 3.18 (LHL1's scoring called again) |

Four statistics on the same pairs give 0.19 to 0.60. That spread is as large as the quoted error and is not in it. CANNOT TELL is right.

**A known fault of the catalogue was overlooked** (`lhl2_core.py`, `desi`, through RBS1's `catalogue`): star masses of galaxies with an SDSS redshift are about 0.16 (red) and 0.11 dex (blue) too high. MSS1 says never to use them unrepaired. With MSS2's repaired masses the lane's own reading gives t 0.56 (0.31 to 0.83), +2.4 / -1.5, CANNOT TELL; near half 1.27, far half 0.31. Harmless, but it must be said.

## 2. Near half against far half

- **How large?** 1.7 errors by the lane's own later count (`lhl2_after.out`), 2.9 in the blind program, 1.4 and 0.3 by my two statistics. Dealing whole crowds into two made-up halves gives as large a gap in 12 of 100 cases. **Chance is a fair explanation.**
- **Part of it has an address: pairs with an SDSS redshift.** They are 39 per cent of the nearest ring's pairs in the near half and 18 in the far half. In that ring they are wider than pairs with two DESI redshifts: 340 against 255 km/s for N = 2, 399 against 318 for N 3 to 4; ln ratio 0.26 +- 0.07, in both halves alike (0.23 and 0.25). Farther out there is little difference. Without them the lane's statistic gives near 0.62, far 0.12, less than one error apart. (Seen after the fact.)
- **Not the cause:** the mass scale (above); any single patch of sky (near stays at 0.73 to 1.09); a steady trend with distance (seven slices: 0.56, 1.20, 2.21, 0.32, 0.04, 0.30, 0.67, +-0.5 to 1). The mass limit just touches the survey's brightness limit at z 0.19; the number per volume falls by a quarter from z 0.05 to there. That alone was not tested.
- **Not tested:** k-corrections on their own; SDSS spectra against DESI's for the same galaxy.

**Why it matters beyond the halves:** SDSS redshifts exist here for galaxies that DESI's fibres missed. The measured pairs near the middle are then no random sample, and those still unmeasured may be fast too. If they are like the SDSS pairs, t rises: lane's statistic 0.56 to 0.61, mine 0.8 to 1.0 +- 0.4 to 0.6. So "own redshifts only: SLOW" is the least fair row.

## 3. Too few companions near the middle

Number over that at 400 to 800 kpc, three inner rings (errors 0.003 to 0.006):

| DESI measured | mended by listed redshifts | mended by brightness | box: all lost ones | main | half | none |
|---|---|---|---|---|---|---|
| .073 .183 .312 | .077 .187 .313 | .085 .199 .322 | .138 .251 .353 | .113 .241 .352 | .099 .224 .342 | .086 .203 .328 |

- **The unmeasured share is uncertain by a factor of two.** By listed redshifts it is 16, 13, 11, 11 per cent from the middle out, but a missed galaxy whose borrowed redshift is wrong is not counted, so this is a lower limit. By brightness alone it is 31, 26, 22, 19. The page's "one in five" is thus not shown to be wrong.
- **Fibres matter:** 62 arcsec covers 93 per cent of the nearest ring and 49 of the second. A box with the main number, in which 3 of 10 pairs closer than 160 kpc lose one member, gives .071 .182 .341: DESI's two inner rings. That loss is a guess, probably on the strong side; the third ring stays unexplained. Blending is no issue at 50 kpc (15 arcsec at z 0.2).
- **Taken at face value DESI's counts lie below even a box with no lost galaxies at all.** So they do not measure the number of lost ones; box and sky differ in something else too.
- **Which way:** random fibre losses hardly move t (+0.02 to +0.12 here; blind -0.2) but make lost galaxies look too few. Truly fewer lost ones lower t and open the window further on both footings.

## 4. The claims

1. **"Not as fast as the gas simulation has them": TOO STRONG.** 3.4 (4.1) is the distance to a box set at exactly 1.56, a number with an error of 0.27. Crowds against crowds it is **1.6 errors in this program** (`lhl2_after.out`), 2.5 in the blind one, not "2 to 2.5". By row the distance to 1.56 runs from 0.8 (near half) to 4.9.
2. **"The line does not hang on t any more": WRONG as a general sentence.** It turns within reach of the data (section 5, sentence 3). **Three of the blind program's rows read CLOSED on canonical** (stronger pull 3.01, own redshifts 3.22, far half 3.22), and three more at t less its error; RESULT.md leaves that out. On alt the "one error faster" value is 3.03, with 0.1 or more of noise from viewing directions; with half the number alt opens above t = 0.05. The frozen rule says STILL OPEN because of just this; "firmer" in the title overrides it after the fact.
3. **"The number opens the window, not the speed": WRONG as an either-or.** Canonical W1 starts at 3.50. The main number at t 0 gives 2.91, all kept at DESI's 0.49 gives 2.94, both give 2.42. True and useful: a slow sky does not close the window if the main number holds. And that number is **not** "the simulation's own count": LHL1 took it from counts of the real sky (its criteria, line 12).

Fair as they stand: word A, FRAGILE; t is a speed for a place; an open window is no evidence for a clock; the sabotage; the correction on SLOW.

## 5. What must change in RESULT.md

1. Title: "... CANNOT TELL, so the closing line is STILL OPEN on both footings. At the measured t the page's rule would read not closed on canonical and closed on alt, both near a turning point."
2. Claim 1: "DESI leans slower than the gas simulation: 1.6 errors crowd against crowd (blind 2.5); 3.4 (4.1) against a box set at exactly 1.56, about 2.7 (3.4) with that number's own error. The near half does not show it."
3. Claim 2: "Within one error of t the line does not change, if the main number holds. It turns at t = -0.08 on canonical (2.7 errors away, blind 1.0) and at 0.84 on alt (1.2 errors away, blind 2.1). In the blind program three of 13 rows read closed on canonical."
4. Claim 3: "On canonical fewer lost galaxies or faster ones would each just open the window alone (2.91 and 2.94); together 2.42." Replace "the simulation's own count" by "LHL1's count from the real sky".
5. Halves: "1.7 errors apart here, 2.9 in the blind program; chance is possible. Pairs with an SDSS redshift are wider near the middle and more common nearby; without them the halves are less than one error apart."
6. Counts: "This cannot be read as a number of lost galaxies: DESI lies below even a box without any, and fibre losses near the middle are uncertain by a factor of two." Drop "That speaks for fewer lost galaxies"; for none at all add alt, 2.28, open.
7. Missing redshifts: "one in six to one in nine by listed redshifts, a lower limit; by brightness one in three to one in five."
8. Add: "Star masses of galaxies with an SDSS redshift are on another scale (MSS1); repaired, t is 0.56 (0.31 to 0.83), same word."

## 6. Not checked

LHL1's scoring and its simulated pairs (called, not rewritten); Simba's crowds; a second simulated volume; DESI's real fibre assignment; the blind program's code line by line.

LHL2 review; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled
