# GRH7 departures from the frozen page

## D1. The four controls once more, with smaller cubes and half of every step (31 December, late, EST; after the grade, before any of these runs)

**What was seen first.** The page's word is graded: NO WORD on both footings ([RESULT.md](RESULT.md)). None of the four controls has a reading, because each strays in energy by 0.055 to 0.075 of the binding with half steps. Their numbers at every radius, and how far apart their galaxies end, have also been seen.

**What is run.** The controls of the four falls that missed (equal halves, past each other at 0.1 and 0.2 of R, both footings) are run once more. Each uses the same start and seed, one push for all calm charge, healing and w_b = 750, with OWH9's `FINE`: smaller cubes (nref=2, bl=.65) and half of every step (h=2.5e-4, eta=.15, hmin=1e-5). Each runs once, with no further halving. The runner lists them as the set `fine` ([grh7_run.py](grh7_run.py)); this is the same pattern as OWH10's D7, which ran its finer controls after its vote.

**How they will be read (fixed now):**

1. A finer control whose energy strays by **less than 0.05** of the binding has a reading.
2. **With a reading**, the page's rule applies. If the control misses (more than 0.10 dex) at place 8, 9 or 10 of 11, which is the place of its fall's miss or one next to it, **its fall has no reading**: the miss belongs to two halves that have not settled, under any rule. If the control is on the law at all three places, **its fall's miss stands as a reading off the law**. (Under the page, one halo and no runaway are needed as well.)
3. **Without a reading**, its fall has none, as in the grade.
4. **A word after the fact** is counted for each footing by the page's count: six falls, four already on the law. It stands **beside** the page's NO WORD and does not replace it, and the record quotes both.
5. **Beside, no vote.** For each finer control, whatever its energy, the lines of OWH10's D7 are printed at its fall's own place 9: off by 0.08 or more means slow settling under any rule; within 0.05 means the miss belongs to the rule; anything between says nothing. How far apart its galaxies end is printed as well.

**Said beforehand.**

- OWH9's D10 and OWH10's finer runs found that energy strays **more** in finer runs, not less. OWH10's two finer controls strayed by 0.057 and 0.058.
- Expected, each footing: every finer control without a reading, so NO WORD again, 0.6; IT DOES NOT 0.25; A REAL FALL MAKES THEM ONE 0.15.
- The two falls nearest the line, which the page asks to run finer after the vote, are not run here, because with no word they turn nothing.

**How they run.** Four at once with `nice -n 10`, beside other lanes at a load of about 35. The original controls took 1 to 3.5 hours with full steps and 1.5 to 3 hours with half steps; these will take longer. Runs go on from their saves if stopped.

## D2. The page's finer falls after the vote: the two falls nearest the line on each footing (1 January 2027, morning, EST; before any of these runs)

**What was seen first.** Everything in D1, and that two of D1's four finer controls (both on alt) have finished. Only the runner's log lines for them were seen: that they finished, and in 260 and 380 minutes. Their files have not been opened or graded, and D1's grader has not been run.

**Which falls.** The page says: "After the vote: the two falls nearest to the line, on each footing, with OWH9's finer cubes and half steps. FRAGILE if one turns." Nearest means the smallest gap between the fall's worst miss (largest of its 11 misses, unrounded, from the graded runs in grh7_table.out) and the line of 0.10 dex:

| footing | fall | worst miss | gap to the line | graded reading |
|---|---|---|---|---|
| canonical | equal halves from rest | 0.0932 (place 1) | 0.0068 | on the law |
| canonical | equal halves past each other at 0.1 of R | 0.1252 (place 9) | 0.0252 | no reading (its control has none) |
| alt | equal halves past each other at 0.1 of R | 0.1283 (place 9) | 0.0283 | no reading (its control has none) |
| alt | 0.15 of the whole, head on (half-step run) | 0.0707 (place 1) | 0.0293 | on the law |

The next on each footing is 0.0333 (canonical, 0.15 head on) and 0.0359 (alt, equal head on), so the choice is not close.

**What is run.** These four falls once more, each with the same start, seed, law (bag, w_b = 750, healing) and end time as its graded run, but with OWH9's `FINE` in place of the page's cubes: smaller cubes (nref=2, bl=.65) and half of every step (h=2.5e-4, eta=.15, hmin=1e-5). Each runs once, with no further halving. The runner lists them as the set `finefalls` ([grh7_run.py](grh7_run.py)).

**How they will be read (fixed now):**

1. **Its own reading.** A finer fall whose energy strays by **0.05 or more** of the binding cannot be read. It says nothing; its fall keeps the graded reading, and this is reported.
2. **On the law.** Otherwise the page's lines apply to it: within 0.10 dex at all 11 places, smaller mark 0.05 or less, broken share 0.10 or less.
3. **A finer fall that misses.** Its control is the finer control of the same fall, D1's recipe (one push for all calm charge, `FINE`, once). For the two falls at 0.1 of R that control is already one of D1's runs. For a fall from rest or head on, none exists; it is then added to the runner and run once, and the count waits for it. If the control has no reading (energy 0.05 or more), or misses at a place where the finer fall misses or next to one, the finer fall has **no reading**. If it is on the law at all those places, the finer fall's miss stands **off the law**.
4. **Turns.** A fall turns when its finer reading differs from its graded one: on the law, off the law, or no reading. **The page's word on a footing, NO WORD, is marked FRAGILE if one of that footing's two finer falls turns.** FRAGILE does not change the word.
5. **A word after the fact.** It is counted for each footing by the page's count over the six falls, as follows. A fall run finer takes its finer reading, unless rule 1 left it unread. The fall at 0.2 of R takes its reading by D1 (its finer control). The other three keep their graded readings. It stands **beside** the page's NO WORD and D1's word, and replaces neither.
6. **Beside, no vote.** For each finer fall, whatever its energy: its misses at places 1, 9 and 11 against the graded run's, and how far apart its galaxies end against the graded run's (91 to 103 kpc in the falls at 0.1 of R).

**Said beforehand.**

- OWH9's D10 found that energy strays more in finer runs. The graded falls strayed by 0.016 to 0.040, and their controls by more.
- The two falls on the law miss most at place 1 (2 kpc), where smaller cubes matter most, so they may move by a few hundredths.
- Expected, canonical: FRAGILE 0.5; a finer fall that cannot be read, 0.3 each. Alt: FRAGILE 0.35, the same 0.3 each. The word after the fact: NO WORD 0.55, IT DOES NOT 0.25, A REAL FALL MAKES THEM ONE 0.2, on each footing.

**How they run.** Four at once with `nice -n 10`, beside D1's two canonical finer controls, which are still running, and beside other lanes at a load of about 40 to 50. The graded falls took 2 to 16 hours. The fall from rest runs to 10 billion years, so these runs may take a day or more. Runs go on from their saves if stopped.

## D3. D1's places set right to the page's words, found when the two alt finer controls were graded (1 January 2027, EST; after the alt controls were graded, before either canonical control is in)

**What was seen first.** Both alt finer controls, graded by D1's grader (grh7_fine.py), with every number. Neither canonical finer control had finished: neither file has a RUN line. None of D2's finer falls had finished.

**The clash.** D1 says the page's rule applies, and names the places that count as "place 8, 9 or 10 of 11, which is the place of its fall's miss or one next to it". That takes place 9, the worst miss, as the only place of the miss. The falls miss at more places than that (grh7_table's numbers, unrounded):

| fall | places off the law | the page's "the same or next to it" | D1's list |
|---|---|---|---|
| canonical, past at 0.1 of R | 9, 10 | 8 to 11 | 8 to 10 |
| canonical, past at 0.2 of R | 8, 9, 10 | 7 to 11 | 8 to 10 |
| alt, past at 0.1 of R | 9, 10 | 8 to 11 | 8 to 10 |
| alt, past at 0.2 of R (half steps) | 8, 9, 10 | 7 to 11 | 8 to 10 |

So the two readings differ at R (place 11) for all four falls, and at place 7 for the falls at 0.2 of R. The page's frozen rule is: "if that misses as well, at a radius next to it or the same, the fall has no reading". The grade (grh7_grade.py) also used D1's list of 8 to 10. It changed nothing there, because no control had a reading.

**What governs (fixed now, before the canonical controls are in).** The page's words: a control with a reading that misses at any place where its fall misses, or next to one, leaves its fall with no reading. D1's list is printed beside. The same rule goes into D2's grader for the fall at 0.2 of R, which D2 reads by D1; D2's own rule 3 already used the page's words.

**Said openly.** The clash was found because it turns alt's word after the fact. The alt control at 0.2 of R has a reading and misses only at R (−0.137), which is next to its fall's miss at place 10. By the page's words that fall has no reading. By D1's list its miss stands off the law. The page's words are chosen here because they are the frozen rule and D1 says the page's rule applies. They are also the reading that takes the good word away on alt, so the choice does not lean toward it. For canonical the rule is fixed before its numbers are seen.

Information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
