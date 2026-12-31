# LSS1 result. Question 1: by the rules' own recipe the small satellites are TOO LIGHT, in two programs. Question 2, the motion, does not count: the program is at fault. Step 0: LTF1's 104 graded runs recount the same, and no capped loop ever stopped at its cap

2026-12-31. [Frozen page](FROZEN_CRITERIA.md) cecd67148c, alone, before any program of its two questions; [departures](DEPARTURES.md); [program](lss1_weight.py) and [what it printed](lss1_weight.out); blind second program [LSS1B](../LSS1B_blind_weight/RESULT_BLIND.md). **Information only; adopts nothing; moves no gate word.** kappa = 1/2, 5.41 and L\* are FITTED. **Alt only.** Cold dark energy, never a particle.

**In plain words:** the rules that passed LTF1 say how much cold charge a galaxy at rest holds. Applied as written to the 26 satellites of the Milky Way on SDR1's list, that recipe leaves 11 or 12 of them with no cold charge at all and most of the others with very little. Their stars would then move about nine times slower than is measured (middle of the 26). This is not about how bits join or meet, and it is the same for sets P and J.

## The weight at rest

Measured spread of star speeds over predicted, middle of 26 (G is its logarithm), and how many satellites are 3 errors or more off. The line for "the recipe gives the weight" is FWT1's of 24 December: |G| at most 0.10 and at most 3 off.

| body | first program | blind second program | word |
|---|---|---|---|
| **L, the letter of the rules page** | G +0.953 (9.0 times), 19 of 26 off | G +0.934 (8.6 times), 19 off | **TOO LIGHT** |
| S, the same charge per star as the page's galaxies (13.07 times the stars) | G +0.310 (2.0 times), 11 off | G +0.305, 11 off | TOO LIGHT |
| F, supply without end, stars as the rules have them (Hernquist) | G +0.108 (1.28 times), 4 off | G +0.107, 3 off | TOO LIGHT, by 0.01 |
| F with stars as a Plummer ball (FWT1's own body, on record) | G +0.054, 3 off | | has the weight |

- **Rows for body L.** Plummer stars: G +1.08, 21 off (second program 20). Measured speeds lower by one error: G +0.84, 12 off. Neither turns the word, so it is not fragile.
- **Classical nine and faint seventeen apart, body L.** Classical: G +0.15, 5 of 9 off. Faint: G +1.23, 14 of 17 off.
- **Who is carried by the letter.** Fornax (0.8 errors under the prediction), Leo I (0.1), Sculptor (1.5 over), Carina (1.5 over). Draco is 11 errors over, Ursa Minor 14, Canes Venatici I 11, Bootes I 10.
- **Why.** The recipe lays cold charge only where the pull of the stars themselves is above 0.0057 a0. In a faint satellite it is below that everywhere.

## Checks

- Known answers, all four hold: FWT1's stored numbers come back from its own program; its body through this lane's driver gives the same (G +0.0540 against +0.0539, 3 off in both); for the galaxy "3e10" of the rules the driver's cold mass is that of LTF1's second program to 2 parts in 10,000.
- Sabotage, three runs with outputs of their own: measured speeds doubled turn FWT1's body from "has the weight" to TOO LIGHT, halved to TOO HEAVY, and a threshold ten times larger to TOO HEAVY.
- In SI units, by the second program: the pull of Segue 1's stars at its middle is 4.5e-13 m/s^2 against the line of 6.4e-13, so no cold charge; Draco's measured speeds ask for 2.2e7 Msun inside 4/3 Rh and the letter gives 3.4e6.
- The two programs differ only where a satellite sits on a line and the printed list rounds its mass or size (departure H2): 12 or 11 without any cold charge.

## What it means

- **The rules that passed LTF1 are not yet a theory of small satellites, even at rest.** What is missing is a rule for how much cold charge a body holds. The rules page fixes that by hand for its two galaxies.
- **Giving every body the same charge per star as those galaxies does not do it** (body S, twice too slow).
- **A supply without end comes near,** as FWT1 found, but no rule on record gives a supply, and with it the word hangs on the shape given to the stars.
- **It does not speak against the joining rule,** nor against the law for a lone large galaxy. Whether it closes anything is Carl's to say.

## What it does not say

- Nothing yet about motion. Seven satellites that the letter gives cold charge are being run through the Galaxy under the same rules, with an ordinary control, a control that must tear a satellite, and three sabotage runs. A blind second program is owed for that question.
- Nothing for canonical.
- Not blind: the page says that a rough sum had shown the outcome before it was frozen. The lines are FWT1's, fixed a week earlier.
- The stars are Hernquist spheres because the rules page has them so. Real dwarfs are nearer to Plummer balls, and that row is worse for the letter.

## Step 0 of the brief

- **The threshold of set J's guard.** The second program of LTF1, which made every run of its grade, tests the sum S^2 against 100, as the page writes it (line 206). The fault reported for LTS2 and LTS3 is in the first program and does not touch LTF1's grade.
- **The capped loops: neither ever stopped at its cap.** All 104 graded runs of LTF1 were run again with counters in a copy ([program](step0_caps.py), [what it printed](step0_caps.out), finished 17:45 EST on 31 December):

```
runs counted: 104 of 104 | the same as the graded run in every number: 104
held loop: 115408 calls, 0 stopped at the cap of 500 passes, most passes in any call: 21
middle loop: 0 calls stopped at the cap of 100 passes
```

  Every run gives its graded numbers again to the last digit. Step 0 changes nothing in LTF1's grade.

Termination line: LSS1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.

## Where the lane stood at 11:30 EST on 31 December, and what lands by itself

Nothing in this section is a result of question 2.

- **Question 1** is final as written above, in two programs.
- **Question 2** is running: the 74 runs of the first queue (the tearing control, the sabotage runs, set P alone and in the host, the ordinary control, set J alone). 17 had finished when this was written. The grader, `lss1_grade.py`, was committed before any run of the vote was in; it was tried once on the runs that were in, to see that it reads them, and was not changed.
- **Step 0, the recount of LTF1's 104 graded runs with counters on the two capped loops.** So far:

```
runs counted: 8 of 104 | the same as the graded run in every number: 8
held loop: 10416 calls, 0 stopped at the cap of 500 passes, most passes in any call: 11
middle loop: 0 calls stopped at the cap of 100 passes
```

  The other runs of the recount are still to be made. The reading of the code stands as written above: the program that made every graded run tests the guard on the sum, as the rules write it.
- **A program finishes the lane without anyone waiting**, `lss1_finish.py` (its log is `_external_data/lss1/finish.log`). It waits until the other lane's runs are gone and lets the paused runs go on; waits for both queues; runs once more any run that stopped without a result; makes set J's runs in the host only if at least four voting satellites keep known answer K1 alone under set J (if fewer do, the frozen page says NOT EVALUABLE for set J); then writes `step0_caps.out`, `lss1_grade.out` and `lss1_grade.json` into this folder. It commits nothing.
- **Owed after that.** Read the two files. If any graded run of LTF1 stopped at a cap, or differs from its graded numbers, that comes before everything else. Commit the grade with a message that carries no word and no number about the motion. Compare with the other lane on the same job (SSF1), which serves as the independent second program for the motion: neither lane has opened the other's files, and neither does until both grades are fixed. The three rows of the frozen page that carry no vote (supply without end out to three half-light radii for four satellites; the host's charge with Jeans speeds; twice the bits) are not run. No page for mergers is written: that waits for the satellites to be graded by both programs, and for Carl's word on what question 1 found.

## Question 2 does not count: the program is at fault (found in the early afternoon of 31 December)

The other lane on the same job found that LTF1's second program, on which both lanes build, lays its grid on the stars; a body that is mostly cold charge then pushes itself along. LSS1's copy has the same fault. In LSS1's own runs a satellite alone, with no host, wanders by itself over 5 Gyr: Draco 18.6 kpc, Sculptor 22.6 kpc and Fornax 25.9 kpc under set P (in the ordinary control Draco 65.9 kpc, Sculptor and Fornax 1.0 kpc). A lone body must stay where it is.

The frozen page's known answer K4 saw the symptom: the orbit's inner radius is off by more than 2 per cent for four of the seven voting satellites, so fewer than four vote and the letter is NOT EVALUABLE. The cause goes further than K4, though: no run of question 2 in this lane is to be read as a test of the rules in motion, for any satellite or either set. `lss1_grade.out` is kept as it fell (commit 551c2fad20, fixed before the other lane was opened).

The runs are not repeated here. The other lane's second asking, with the grid on all the mass, is the one that counts, and it needs a second program that does not build on the same grid. Question 1 uses no program of motion and stands as written. LTF1's own graded runs, whose bodies are 93 per cent cold charge, were checked for this fault by the other lane (LTC1), which reported them not touched; its page is not opened from this lane until the second program for the satellites (LSS2) has fixed its grade.

## What landed by itself (17:45 EST on 31 December)

`lss1_finish.py` ended both queues. `step0_caps.out` is the recount above. `lss1_grade.out` and `lss1_grade.json` now hold all 74 runs of question 2; they are kept as they fell and, for the reason given above, are not to be read as a test of the rules in motion. Set J's runs in the host were not made: by the frozen page they wait for at least four voting satellites to keep known answer K1 alone under set J, and none did.
