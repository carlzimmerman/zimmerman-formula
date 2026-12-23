# TCL4B: review of TCL4's result page by the second reader

2026-12-23. Read after my blind words were fixed. No new runs. Cold dark energy, never a particle.

## Verdict

**CONFIRMED WITH CORRECTIONS. The word stands on both footings: SHUT FOR LUMPY CLUSTERS TOO, not fragile by the page's own list.** My reading of the raw run files gives the same C within 0.11 and the same word in every voting case. D1 is within the page's letter and does not make the word. The section on the heavy body draws the right conclusion, but its table says more than was searched. Four points must change; none moves a word.

## Must change

1. **The heading "highest cold mass over the law's, in the 16 voting runs" is not true as written.** Only the four heaviest clumps of each run were ranked, plus the body's own. I tried every cold point as a centre. In all eight runs at 2 Gyr there are places with 3.5 to 4.8 times the law within 100 kpc (at least 20 points), and without a loss up to 2.0 times in seven runs and 78 times in the eighth (start 14, alt). Places with no ordinary matter at all are left out; there the ratio has no end. These are small halos with almost no ordinary matter (at 2 Gyr 0.1 to 0.4 per cent of the cold mass). The law gives nearly nothing there, while the clock pushes only above its limit. In the four I worked out, K is 0.05 to 0.07 against a limit of 0.08 to 0.09. So they are the clock's own threshold at work, not cluster cores. Say "of the four heaviest clumps", and tell this. A reader who repeats the search will find these places at once.
2. **Give the plain mass; it is the stronger proof.** The most cold mass within 100 kpc of any place in any of the 16 voting runs, at the last moment, is **3.3e12 Msun**. Real clusters hold 11e12 (X-COP, typical) and 22e12 (CLASH). **The poorest of the 28 holds 4.0e12.** This needs neither the body, nor the law, nor the ordinary matter in the run. The cores of the controls that vote hold 9 to 20e12.
3. **The table does not agree with the output it names.** `tcl4_clumps.out` ends with +0.25 and +0.14 for alt at 2 Gyr (1.28 and 1.15 times), because it also counts the tries that do not vote. The page prints 1.14 and 1.09. I get the page's eight numbers when I leave those tries out, so they are right, but no output shows them. Print the maxima of the voting runs alone, or say how they were made.
4. **D1: say what follows if a reader refuses it.** The page does not. By D1's own text alt would then be **NOT EVALUABLE**, not milder and not open. The numbers do not hang on it: with start 12 alone for the X-COP like kind, alt reads 8.5 at 2 Gyr (unchanged, since start 12 is the kindest there) and 15.7 without a loss (now 14.2). The uncounted tries would read SHUT too: 8.1 to 8.2, and 13.4 to 13.5 without a loss.

## Is D1 fair?

- **Within the letter: yes.** The page says the fine part is made larger and the run made again. It sets no number of tries. The fifth part contains the fourth.
- **Two things differ from the page's way.** The fifth part was laid from full runs, not from the coarse ones. For the run without a loss on alt the third try was stopped and the fourth left out. Both make sense; the second is told only in `DEPARTURES.md` and should be on the result page. That page calls the stopped try unread, but its log prints the ratio round the body as it goes (0.30 at the last line, far below the law).
- **What can be shown.** The commit 1606b055eb holds D1 for the 2 Gyr run. The paragraph on the run without a loss says "written before that run", but it is not in any commit. Say so, or drop the phrase.
- **Told fairly otherwise.** "Not blind" is said twice. The clean core came out lower (+0.03) than the coarse ones (+0.15 to +0.18), so the coarse tries erred to the clock's side. One of them (+0.18) would have turned my harsher "stars twice" row to CANNOT TELL.

## Should change

5. **"Not fragile" on alt needs its neighbour in the same place.** With the stars doubled in both kinds, my own run has 0.04 in ln left on alt, less than its counting error of 0.06; TCL4's has 0.07. That row is not on the frozen list, so the word is right. But the table of words should point to it.
6. **"What the push leaves is hardly a cluster" belongs in the plain words.** The start 14 run on alt that votes is a small group: 4.5e13 to 7.2e13 Msun, a tenth of the ordinary matter wanted, 18 to 19 Mpc from the middle. Without a loss it is the kindest X-COP like run on alt. A lay reader will think that grown clusters were weighed.
7. **"The starts were chosen by that alone" is unclear, and hides good news.** All seven controls had a thick core (+1.49 or more on both footings). The three left out failed on the mass of the body only. So no start was dropped for a thin core.
8. **"4 to 6 times" is canonical.** On alt it is 3.7 to 5.7. And "4 to 6 times more" should be "4 to 6 times as much".
9. **The clump reading is one moment only.** Said in the text, but not in the sentence in bold. Add "at the end".
10. **50 kpc:** TCL4 reads it round the body, my program round the densest cold place. Say so where the two are compared.
11. **"Cold matter"** in the plain words should read "cold dark energy".

## What I checked, and how

- **k_run of all 16 voting runs and 7 controls** from the stored masses, with my own formula for the body off the centre: same as the page to the second decimal. Core at the last moment from the end states, with my own search: same within 5 per cent; my search moves the centre a little further and finds up to 5 per cent more. No heavy point in any voting core.
- **C with my statistic** (own random draws, one k_run for each kind):

| | canonical, none | canonical, 2 Gyr | alt, none | alt, 2 Gyr |
|---|---|---|---|---|
| TCL4 | 15.86 | 9.13 | 14.23 | 8.53 |
| mine | 15.76 | 9.10 | 14.17 | 8.51 |

- **Rows:** all SHUT in mine too. Lowest: common error 0.3 at 6.25 and 5.84; stars twice in both kinds 5.85 and 5.34. I did not remake the frozen form of "stars twice"; I saw that it is TCL1's.
- **Controls:** pairs at -3.59, -2.25, -1.66, -0.32 on canonical and -3.69, -2.31, -1.72, -0.33 on alt. The line is met. The body shares agree.
- **Body in the heaviest clump:** 6 of 16, as the page says.
- **Order of the work:** by file times every control was finished before the first full run with a push of its start.
- **Momentum, sabotage, softening and known answers:** page against outputs only, all agree. Programs read, not run.
- **Not checked:** the forces themselves, times before the last 2 Gyr, and clumps away from the body at any time but the last. The real clusters come from the same tables in both programs.

TCL4B; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled
