# RDS1 result: the edge-on discs cannot decide on the law that reads ordinary matter only

2026-12-22, on Carl's request. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Pairs are canonical / alt, never pooled.
Rules: `FROZEN_CRITERIA.md` (alone, before any program), addenda A1 (before the real fit), A2 and A3 (a sharper test; **not blind**). What went wrong on the way: `DEPARTURES.md`.
Data: Desmond and Ferreira 2026, arXiv:2610.24618, Zenodo 23343105 (CC BY 4.0).

## Answer

**SYN14 said "ruled out, 15.9 / 15.8 errors". That does not stand.** Its discs were 1.4 to 1.8 times too large, and it did not count errors in the tables. With both repaired there is still no trace of a bend, but this law could be right and the bend too small for us to see.

| | canonical | alt |
|---|---|---|
| **First test (frozen before everything): the table's halos** | **NO POWER** | **NO POWER** |
| bend found over bend forecast, kindest case | -0.00 +- 0.10 | -0.01 +- 0.09 |
| **First test: TTG1's written theory, its own halos** | **NO POWER** | **NO POWER** |
| Sharper test (designed later, not blind): the table's halos | STRAINED, FRAGILE, 3.9 errors | STRAINED, FRAGILE, 4.1 errors |
| Sharper test: TTG1's theory, counted halo x 1; 0.77 / 0.67; 0.61 / 0.59; 0.53 / 0.50 | 4.7; 4.2; 3.8; 3.5 errors | 5.3; 4.3; 3.7; 3.6 errors |
| Sharper test: TTG1's theory, thinnest halo (x 0.32 / 0.30), **which decides** | **NO POWER**, 2.6 errors | **NO POWER**, 2.1 errors |

The rule set beforehand was: the milder word is the headline. So the headline is **NO POWER**. The discs lean against this law, clearly so if galaxies have ordinary full halos, but they do not exclude it.

## In plain words

In this kind of theory neighbouring galaxies pull a galaxy's stars and gas a little harder than the cold halo around it. The flat disc should then bend slightly inside its halo, to a side that can be worked out in advance. We worked it out for 3,968 discs seen from the side and compared it with their measured shapes.

Two things make the forecast weaker than SYN14 thought. A smaller disc is stiffer and bends less: about 0.6 of the old forecast if the halo does not move, about 0.4 if it does. And our tables are not perfect. If the masses, sizes and neighbours are off by their usual errors, our forecast points partly the wrong way, and even a true bend would be found at only a third to a half of its size.

## First test

- The share of a true bend that survives the errors in the tables is 0.326 / 0.316 by the frozen recipe (smallest of 42 cases). Measured a second way, with full made-up skies through the real fit, it is 0.47 / 0.45. The two differ by more than 0.10, so as promised: with the second one the first word stays NO POWER, and the second becomes NOT DECIDED (`rds1_second_factor.out`). No word gets stronger.
- No bend in any of 312 cases; the largest is 1.1 errors from zero.
- The word is not fragile (strongest 1 per cent of discs out; other colour). The strongest tenth of the forecasts carries over 80 per cent of the weight.
- Controls: forecasts turned by 90 degrees and forecasts handed to the wrong disc give nothing. A bend put into the real shapes changes both words on canonical and the first on alt. **On alt it does not change the second word**, which stays NO POWER; that control does not bite.

## Sharper test

Errors in the tables do not remove a bend from the sky, they blur our forecast of it. So here the blur goes into each disc's forecast (120 possible truths per disc), and made-up skies say what the result is worth.

- **It took three tries.** The first design was not usable by its own rule: it gave the made-up observer the table errors twice. The second failed its check (a true bend of 1 was found as 0.80). The third finds 0.84 to 0.88: **by its own line of 0.85 two of five checks still fail, one by a hair.** It was not tuned further. What is still lost is taken off the bend the theory must show, so the least bend asked for is about 0.45 of the forecast, not 0.55 (DEPARTURES 8, written before the real sky was run). The real sky was opened only with the third, except for one case of the first.
- The real sky looks like skies without a bend in every case.
- Skies with the whole bend are 6.0 to 7.7 / 5.9 to 8.0 errors away for the table's halos and the four thicker amounts, 4.0 / 3.8 for the thinnest.
- *Attacks, the table's halos.* STRAINED also at heights 0.1 and 0.3 (3.3 to 4.0 errors), with inner slope 1 (4.9 / 5.2) and in the other colour (3.3 / 3.1). With table errors 1.5 times larger: **NO POWER** on both. With the strongest 1 per cent of the discs out: STRAINED at 3.1 / NOT DECIDED at 2.5. So both words are FRAGILE.
- *Attacks, the thinnest halo.* NO POWER in all that were run (errors x 1.5, strongest 1 per cent out, other colour). Its heights and slope were not run; the word is already the lowest.
- *Control.* The real shapes with a true bend put in (table and thinnest halo, both live halos, both readings, both footings) are graded by the same lines and are never called strained or ruled out (`rds1_sharp2_word_*_MUTATE.out`).
- *What "errors away" means.* The real sky looks like one without a bend, so its distance is about the power of the test, give or take one. A distance near 5 (the thickest halo, alt: 5.3) is luck of the draw and is not claimed as ruled out.

## Checks by others

- **A second program**, written by an AI agent from a brief alone, before our fit: no bend, live halo -0.05 +- 0.05 on both. Its live halo gives nearly the same bends as our second one. Not fully blind: it had seen one-line summaries of the earlier lanes.
- **The same agent then attacked the sharper test** (`blind/REVIEW_1.md` before any real result, `blind/REVIEW_2.md` after). Verdict: the reasoning is sound, leaning a little to the theory's side, but it cannot tell "ruled out" from "strained". Its own program puts the least bend 4 to 6 errors away and the full one 7 to 9. It found a real fault: a shortcut for the bends ran away for a few discs of one halo version. That is mended and the cases it could touch are run again (DEPARTURES 9); no word was set by it.
- **A parallel lane** (`../RGS1_right_disc_sizes`, another session, no look at this folder before its words were committed) graded SYN14's case again with its own programs, frozen first: NO POWER once errors in the tables count, share left 0.47. Its second program, with stronger pulls and its own noise model, still says RULED OUT (5.1 / 5.3 errors); there too the milder word counts. *What both share and so do not check:* SYN14's stored pulls and image step, its likelihood, and SDA1's size factors.

## Weak points

1. The errors assumed for the tables (neighbours' masses 0.3 dex, own mass 0.2, size 0.1, halo mass 0.2, 30 per cent of the neighbours missing) are standard guesses, and the answer hangs on them.
2. The 0.55 (least part of the forecast the theory must show) is SYN14's choice.
3. Left out, as said beforehand: neighbours that move, discs that are not exponential, discs that have not settled.
4. **Errors shared by all discs are not in the sharper test** (a wrong mass scale, a wrong share of missing neighbours). The checker finds that one shared error of 0.15 dex (40 per cent) takes its 5.1 errors down to 3.1, and the full bend from 9.0 to 3.9. The 0.55 is the only allowance for this.
5. Few discs matter: the strongest tenth carries over 80 per cent of the weight.
6. The blind program found that a truly flat disc inside a live halo may bend 6 to 13 per cent more than the recipe says (less in one of ten). That would make both tests slightly stronger.

## What it changes

- SYN14's word falls to NO POWER for a law of the QUMOND form with an ordinary cold halo. A dated note stands on its page.
- TTG1's theory still fails for its other reasons (galaxies, lensing, clusters, the oldest light, cosmic shear). The discs add nothing to that verdict.
- To decide it: better sizes and masses for the 400 discs with the strongest forecasts. They carry most of the weight.

Termination line: RDS1; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
