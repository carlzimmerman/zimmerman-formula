# A clock whose switch weighs all the matter around: run whole (27 December 2026)

**It fails as tested: FAILS AT ONE PULL, NOWHERE BOTH and THE LIGHT, by the lines fixed beforehand, on both footings and in two programs, FRAGILE. The switch pushes back on the matter it reads. In my model galaxies that push gathers in thin layers, and the pull at 30 kpc then swings by about ten to several hundred times the law's. So galaxies no longer have one steady pull, and their light no longer fits. No row takes "one pull" off the list of failures.**

**But the test used wrong galaxies.** In the program it inherits, half the ordinary matter of a galaxy of 1e11 Msun lies outside about 90 kpc. In real discs of that mass half the stars lie within 5 kpc ([sizes.out](sizes.out)). The old clock did not care; a switch that reads how matter is spread does. I found this after the first runs had failed and then added more compact galaxies. **They have no vote:**

- **As graded, 28 of 28 galaxies from 1e10 to 10^11.5 Msun lose their steady pull. Compact ones: 6 of 28, and 2 of 28 with more shells** ([steady.out](steady.out)). Their light agrees with what is measured, in both programs and on both footings.
- **A few times wider than real, it is bad again:** 16 of 28, nearly all in program two. With the inner half compact and the outer half wide: 17 of 28.
- The old clock without this switch, with the same compact galaxies: 0 of 28.

So this version is not saved. For real galaxies it is not settled either, because it hangs on how far out their ordinary matter reaches.

**Run again the same day with galaxies of measured size, with new lines fixed first: [STRAINED on alt, CANNOT TELL on canonical, FRAGILE](real/README.md).** Nothing fails in both programs any more. But about one galaxy in six still loses its steady pull to this push (no vote). **[A switch that weighs a whole closed surface at once](smooth/README.md) stops that: FOUND by its lines, fragile, and not local. [A local action for it](local/README.md) exists, at a price and fragile: small galaxies inside clusters then lose the law much sooner, and [small discs in Virgo](local/virgo/README.md) press on that but do not settle it.** The words below stand for the wide galaxies only.

A repair after a failure ([zones that travel](../zones/travel/README.md)). Rule and lines first: [LINE_WEIGH.md](LINE_WEIGH.md) (4ff5132709); the programs were not committed before their runs. Not reviewed by a second reader. Information only; adopts nothing; no gate word moves; kappa = 1/2 and 5.41 FITTED; footings never pooled.

## The graded row ([word_weigh.out](word_weigh.out), [grade_weigh.out](grade_weigh.out))

| canonical / alt | program one | program two | word |
|---|---|---|---|
| **H1, one pull:** at 30 kpc over the law's, 1e11 Msun | 0.5 +- 16 / 0.1 +- 53 | 2.6 +- 32 / 0.3 +- 80 | **FAIL** |
| the same, 10^11.5 Msun | 0.7 +- 9 / 1.1 +- 14 | -3.4 +- 111 / 21 +- 475 | **FAIL** |
| **H2, it forms:** 1e10 Msun late by (line 10 per cent) | 9 / just over 10 | no answer, runs stop | canonical open, alt not met, by a hair |
| **H3, nowhere both:** most pull over the larger (line 1.1) | 1.58 / 1.20, at 1e10 | 6.6 / 79 | **FAIL** |
| **L, light,** chi-square for 7 (fails from 21.8) | 165 / 67 | 68 / 39 | **FAILS** |
| **C, companions,** push as a speed, km/s (line 150) | 97 / 68 | 121 / 93, from 3 and 2 of 7 masses | PASS |
| **E, heavy ellipticals,** errors | 1.9 / 1.6 | 1.1 / 0.9 | PASS |
| **T,** measured groups and clusters | CURED | the same table | CURED |
| **Z1, Z2,** share of a cluster lit; hearts | 0.001; -0.003 dex | 0.001; -0.004 dex | SAFE, PASS |
| **Z3,** gas discs in clusters, errors | 1.6 / 1.6 | 2.1 / 2.1 | PASS / STRAINED |
| **P,** trough over the heat of the gas (line 0.3) | 0.17 / 0.17 | 0.17 / 0.17 | PASS |

- **FRAGILE:** H3 comes off with another reading width, step, kick or gathering time. L comes off canonical with the step of the page before, and on alt with a sharper reading. H1 stays in every row.
- Program two gives no answer for 13 of its 26 galaxies, mostly those of 10^10.5 Msun and less. A run that stops counts as not met.
- **E passes generously.** NGC 720, 4472 and 4649 are pulled 2.4 to 3.3 times harder than predicted at 8 Re (first reading), the others at most 2.0 times. The wide spread between them makes the mean pass. That is the old failure of the law itself, and this switch does not mend it.

## Why ([separate.py](separate.py), by hand, after the runs)

- The switch reads mass from pull and tide. Where matter is nearly as dense as the mean inside, it reads a much larger mass. Just there the price of adding matter *drops*: a slightly denser layer draws matter in, a slightly thinner one pushes it off. **Matter parts into dense dark layers and thin lit ones, as steam and water do.**
- The drop is worth 3,100 to 5,300 km/s. Matter circles there at 110 to 280 km/s and cannot resist.
- So this is in the rule, not only in my shells: with four times as many shells of both kinds the pull at 30 kpc swings as wildly.
- **Without the push** the swings fall to 0.1 to 0.3 and 12 of 28 galaxies still lose their steady pull. H1 and the light still fail in the wide galaxies, in both programs. So the switch alone does harm there. In compact ones it does none.

## More compact galaxies (added after the first runs, no vote)

"Lost": the mean from z = 0.5 on is more than 10 per cent off the law's, or it swings by 0.3 or more, at 30 or 100 kpc, or the run stops. Seven masses, two footings, two programs.

| | half the ordinary matter within, 1e11 Msun | lost | light, chi-square, program one; two (canonical / alt) |
|---|---|---|---|
| as graded | about 90 to 130 kpc | 28 of 28 | 165 / 67; 68 / 39 FAILS |
| inner half compact, outer half wide | half near 2, half near 90 | 17 of 28 | 13.8 / 15.8; 16.1 / 12.9 AGREES or STRAINED |
| middling | 21 kpc | 16 of 28 (3 in program one, 13 in two) | 6.2 / 6.3; 3.8 / 8.6 AGREES |
| **compact** | 3 kpc | **6 of 28**, all on alt | 6.2 / 12.4; 4.5 / 7.9 AGREES |
| **compact, more shells** | 3 kpc | **2 of 28** | 4.8 / 7.0; 3.8 / 7.3 AGREES |
| compact, the kick's clock without this switch | 3 kpc | 0 of 28 | 5.8 / 6.9; 3.4 / 3.5 AGREES |
| *real discs (SPARC)* | *half the stars within 5 kpc (3.4 to 8.2); hydrogen out to about 32* | | |

- **Real discs are nearest to the compact rows,** a little wider. Gas nobody has seen may reach much farther. In between, my two programs do not agree.
- **By the letter compact alone is not clean:** on alt H1 fails in both programs, at 100 kpc for 1e11 Msun (swing 0.6 / 0.8). With more shells it passes there.
- **Small galaxies that fly apart** (1e10 Msun in six rows of program one) are partly my program's doing. When an inner shell moves out it carries all outer ones along, however light it is. If shells share their momentum when they meet, 0 of 14 compact galaxies are lost, but the graded ones all are (14 of 14).
- **From 10^11.5 Msun up** the law switches off in the outer zone, in compact galaxies too, and the push there is worth 200 to 330 km/s. From 10^11.75 on the pull at 100 kpc swings in nearly every run.
- The lateness of H2 (line 10 per cent) is not this switch's doing: the old clock with compact galaxies is 8.8 to 10.3 per cent late.

## Known answers

- **(a)** With the mark at infinity both programs give back the kick's clock exactly from 1e10 Msun up. **Below that program one misses my line of 0.01:** up to 0.10. The old program moves by 2 to 8 per cent there if its input is nudged by 1e-12. So below 1e10 Msun single runs mean little.
- **(b)** Reading: 0.7 and 0.2 per cent (line 2). **(c)** Push against the energy counted again: within 0.2 and 1 per cent (line 5).
- Patches that never turn round stay dark: 0.0000.

## What it means

- **A switch that weighs all matter is not shown to work.** The page before called it open. It now has a failure by its own lines.
- **What it did well stays:** groups, clusters and what lives in them come out right, and companions are not pushed too hard.
- A fair answer needs galaxies with measured sizes, stars and gas apart, two programs that agree at those sizes, and new lines before the run. The cleaner way is a rule whose price does not drop as matter gets denser, so that no layers form.
- **It touches the older pages.** The [settled clock](../../README.md) and [its kick](../README.md) were run with the same wide galaxies. Their pull is graded over the law's *for the matter inside*, and their light uses measured star masses where the law is on, so the size should not matter. The compact rows without this switch bear that out: one pull in 28 of 28, light AGREES.
- No win for the law, and kappa is not derived.

## What I had expected

FAILS at something: right (0.75). One pull FAIL: right (0.5). Light AGREES: wrong. Companions FAIL (0.6) and ellipticals FAIL (0.5): wrong, both pass.

## Slips

- The wide galaxies are my own mistake from an earlier page, seen only here.
- My first draft of this page said compact galaxies keep one pull. Counting every mass showed 6 of 28 that do not, and the last side row to finish (middling, program two) went against it too.
- A comment I put into `runs_weigh.py` cut off a line. Seven rows ran and could not store; found, mended, run again. No stored number came from them.
- Early printed lines gave the push's speed a thousand times too large. The stored profiles were right, and every grade is worked out from those.
- Not blind. All lone galaxies are round and are made of shells.

## Files

Program one `weigh.c`, `runs_weigh.py` ([runs_weigh.out](runs_weigh.out)); program two `second_weigh.py` ([second_weigh.out](second_weigh.out)). Light: `light_weigh.py` ([canonical](light_weigh_canonical.out), [alt](light_weigh_alt.out)), `second_light_weigh.py` ([second_light_weigh.out](second_light_weigh.out)). Ellipticals, groups, clusters: `heavies.py` ([heavies.out](heavies.out), [compact](heavies_compact.out)). Inside clusters: `clusters_weigh.py` ([clusters_weigh.out](clusters_weigh.out)). Sizes: `sizes.py` ([sizes.out](sizes.out)). Count of lost galaxies: `steady.py` ([steady.out](steady.out)). The word: `grade_weigh.py`, `word_weigh.py`. Known answers: [one](known_one.out), [two](known_two.out), [the kick's clock and empty patches](known_same.out). Runs outside git in `_external_data/one_pull_settled_weigh`.
