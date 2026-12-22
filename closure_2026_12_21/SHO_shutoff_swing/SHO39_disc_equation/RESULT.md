# SHO39 result: is there a field equation that acts like the action inside discs and like the round relation outside? (2026-12-21)

**No equation was found.** About 440 equations and rules were scored on half of the galaxies (robustness versions counted). None that follows from an action beats the round relation by the margin asked for.
**One rule with one fitted number passed on the half that had been held back: the "settling rule". Its word is FITS, NOT A THEORY.** Read it as fragile: a second person's fit repeats it more weakly, and the red team could neither kill nor establish it.
A sharper version of it, tested once in SHO40, did not repeat its lead.
**Discs as a whole prefer the round relation to the action's own disc field, but that is not firm:** the sharpest curves lean the other way (section 2).

Information only. No gate word moves. kappa = 1/2 and the rule's 0.02 stay FITTED. Footings (canonical / alt) are never pooled. Nothing here bears on kappa.
Rules: `../ADDENDUM_A12.md`, `../ADDENDUM_A13.md` (05904e98f7, on the public branch 3dc6ea2991, committed alone before the opening). The words are worked out by `s39_words.py` from the stored numbers and checked against this file.

## 1. The words
Set A = 57 galaxies for the search. B = 57 held back, opened once under A13 and once more for SHO40. X = 39 without a stated beam (decides nothing).
"Size" = strength of the action's disc effect: 0 = round relation, 1 = the action's true disc field.

| question (A13) | on set B | A and B | word |
|---|---|---|---|
| H1 the inner signal comes from discs seen edge-on | +0.04 +- 0.66 | +0.72 +- 0.48 | **NOT CONFIRMED** |
| H2 clean discs are round-like (size) | +0.09 +- 0.31 | -0.09 +- 0.22 | **CONFIRMED, SOLID** |
| H3 the outer lean, size below 0 | -0.80 +- 0.39 | -0.88 +- 0.20 | **CONFIRMED, FRAGILE** |
| H4 a dip in speed at half a disc length | -7.0 +- 5.4 % | -10.2 +- 3.2 % | **NOT CONFIRMED** |
| H5 the round relation holds from 0.8 to 11 lengths | within 3.2 % | within 2.7 % | **CONFIRMED** |
| A12 part 1: damped ripples explain the outer number | A: NOT DAMPED | B: UNCLEAR | A and B: **NOT DAMPED** |

| finalist | gain over the round relation on B, in -2 ln L | word |
|---|---|---|
| round cloud, no constant | -16.1 = -1.6 errors | **NOT FOUND** |
| hollow round cloud, uses the disc length | +42.5 = +1.3 errors, +6.6 without its best three | **FITS, NOT A THEORY, FRAGILE** |
| settling cloud (the settling rule), one constant | **+32.8 = +2.5 errors**, +14.4 without its best three, 37 of 55 galaxies; +60.3 over the action's field | **FITS, NOT A THEORY** |

## 2. How firm is "round-like"?
Clean discs, A and B together. The first row is the registered test; the others were printed beside it and decide nothing, but most of them weaken it.

| | size | ahead, in -2 ln L |
|---|---|---|
| as registered, 111 galaxies | -0.09 +- 0.22 | round relation by 90 |
| second noise model | -0.24 +- 0.22 | round relation by 179 |
| coarser curves, corrected for smearing by their authors, 65 galaxies | -0.30 +- 0.25 | round relation by 74 |
| pull of the gas left free | +0.39 +- 0.25 | round relation by 11 (on B alone the action by 5) |
| without the three strongest galaxies | +0.18 +- 0.18 | |
| **sharp curves alone, 43 galaxies** | **+0.88 +- 0.35** | **the action by 13**; 17 of 43 galaxies prefer round |
| set X, 39 galaxies | +0.49 +- 0.42 | level |

- By zone: beyond two disc lengths the round relation leads by 77. Inside there is no preference for it: seen at up to 65 degrees +0.59 +- 0.30 (action ahead by 5), above 65 degrees +1.31 +- 0.37 (action ahead by 61).
- SHO38's stricter rule (A11) asks for the same answer in sharp and in corrected curves alone. This result would not meet it.
- So SHO38's pattern stands in both halves: like the action inside, at or past the round relation outside. Random gas motion and the gas layer bring the outer size from -1.23 to -0.88. Why the inner discs lean toward the action is not known; H1 was not confirmed, which does not exclude the viewing angle.

## 3. The settling rule
Extra pull = w (the action's own disc field) + (1 - w) (a round cloud of the same mass), w = 1/(1 + (t H0/0.02)^2), t = the time of one orbit there.
Where matter has gone round many times, the extra pull is flat like the disc. Farther out it is round. Half settled means one orbit takes 290 million years, about 48 orbits in all: 2.4 kpc from the centre at 50 km/s, 4.7 at 100, 11 at 230.

| gain over the round relation (errors; without the best three) | A | B | A and B | X | 33 galaxies outside SPARC |
|---|---|---|---|---|---|
| clean discs, a0 free | +30.6 (2.6; +15.9) | +32.8 (2.5; +14.4) | +63.6 (3.6; +39.3) | +19.3 (1.8; +6.7) | +1.0 (0.2; -3.2) |
| canonical / alt | | +28.0 / +32.2 | +54.8 / +62.3 | +17.4 / +20.9 | -0.3 / +0.9 |
| second person's fit (R1) | +21.8 (1.3) | +26.3 (1.9; +9.4) | +47.3 (2.2; +22.5) | +12.2 (0.9; -1.2) | |

After the fact, deciding nothing:
- All 126 galaxies that had no part in choosing it (B, X and the new ones): +53.1 = 2.9 errors (+34.0 without the best three), 83 of 126 gain; canonical +45.1, alt +54.0.
- By sharpness, nothing refitted (`s39_class.out`): sharp curves +30.5 = 2.7 errors, corrected ones +27.5 = 2.3 errors. Unlike the preference in section 2, its gain does not change side with the blur.

**Why it is not a theory.** No action gives it. It is not even a true force field: carrying a body round a closed loop costs 0.7 to 1.3 per cent of V^2 (R4). 0.02 is fitted, and 48 orbits follow from no constant of the record (R3).

## 4. The case against it
- **R1, second person** (own solver, mass model and fit). With a0 free the sign repeats in ten of ten versions on B, +17 to +35, 1.8 to 2.1 errors. On canonical a0 it is +20.4 = 1.5 errors, and with the second noise model only +7.3 = 0.7.
  Its first run misses one condition of A13 by a hair (leftover beyond two lengths -0.54 +- 0.25), which by the letter is NOT FOUND; seven of ten versions give FITS, NOT A THEORY. R1's advice is FRAGILE.
  On A and B it reads the clean size as -0.46 +- 0.18, so H2 would be WEAK there; it rejects the action's field by more than 3 errors in every version of the whole clean sample.
- **R2, red team: open.** Ordinary effects at published size never make the gain (0 of 24 simulated samples in each set). Pushed all one way they do in about half of the simulated pairs, but then the action wins too, which sets A and B do not show.
  The gain is two to four times what the rule itself would give if it were true, it comes from 2 to 4 disc lengths in A and from inside 2 in B, and on set A a plain 10 per cent dip with a round cloud outside does better (+39.6).
  Pure chance would give the result on B in about 1.5 per cent of cases. That number says nothing about faults the galaxies share.
- **Milky Way (R4): mixed.** On the best of nine baryon models the pull toward the plane fits better (43 rows, chi2 57 / 58, action 71 / 79). Only the models with the heaviest local column pass; on the six lighter ones the rule is excluded, and the action, excluded as well, is nearer in 11 of 12 cases. The speeds get worse by 8 to 15 km/s.
- **New galaxies (R5): undecided.** They could hardly have shown it; about 90 such galaxies are needed.

## 5. What was closed or learned about equations
| lane | outcome |
|---|---|
| E1 more potentials, first derivatives only | outside a razor-thin Kuzmin disc every such theory gives one and the same field, the action's kind, below the round relation everywhere (the steps are in Lean, the thin limit is not). Real discs stay open. No member built beats the round relation |
| E2 second derivatives | 108 forms built, 42 versions scored, all lose; forms strong enough to matter are unstable or reverse the vertical pull |
| E3 smoothing over one length | best member loses by 48; its length is about 9000 times what wide binaries allow |
| E4 action plus its own cold dark energy | added on top of the action it never beats the round relation. **Lead without an equation:** a round cloud alone, with a fitted ceiling on its density, gains +46.7 on set A. Not tested on B |
| E5 inertia-type laws (control) | no hybrid gives the pattern |
| E7 round media | no local medium with the one constant a0 is round around a disc; the only stress that works is the action's own, whose field is flattened (argued by hand, not reviewed) |
| W1, W2 | mechanisms in the holes of the proofs, and from the shape back: no equation |
| R3 does the action settle? | no. It has no channel that removes motion and no state to settle into (9 theorems in Lean for the algebra). The nearest physical process, drag on streams, needs an added premise |
| R6 equation of motion | one diffusion equation with a fitted length scores +41.1 on set A at 1.4 kpc, the best of seven lengths (+35.6 at 2). It is no theory: news of new mass needs 2250 Gyr to reach 30 kpc, and a moving galaxy outruns its own field |
| R6 proofs (Lean) | **for two classes of relaxing potential the flat part never settles more slowly than the round part**, the opposite of what is wanted: linear laws with no preferred place or direction (same rate at the same wavelength), and diffusion whose strength depends on radius and on direction, radial or across (for the same radial profile) |
| R7 tipped cloud, SHO40 | real mass that tips into the disc: the best rule on set A without a disc length in it (+51.3 as tested), and it passes the Milky Way's 43 rows on 5 (alt 3) of nine baryon models. Its lead did **not** repeat on set B. See `../SHO40_tipped_cloud/RESULT.md` |

**Not covered by the proofs:** strongly nonlinear laws, linear laws with terms that feed the flat part, vector fields, and real mass that is conserved.

## 6. What it means for the adopted action
- Its true disc field loses to the round relation by 90 in -2 ln L on 111 clean galaxies, mostly beyond two disc lengths (77 there alone). Inside, and in the sharp curves alone, it is level or ahead. Neither law fits a whole disc.
- **Gate G10a does not change.** QX8 graded it with the action's exact disc field on 2026-11-06: 0.0560 / 0.0558 dex, inside its line then (0.110) and the present one (0.0660). R4 reproduces the numbers. G10a is too coarse to see this difference.
- **G10b sees a little of it:** the exact field tilts by +0.170 on canonical (line 0.15, not resolved, standing word NOT DECIDED) and +0.090 on alt (passes); the simple relation gives +0.020 / -0.020.

## 7. What would decide it
Two-dimensional velocity fields and star maps of unbarred discs of similar length whose inner orbits take well under and well over 290 million years. The settling rule puts the deficit only in the fast ones; an ordinary dip follows the disc length in both.
By numbers: a larger sample outside SPARC. PROBES-I (3163 rotation curves, Zenodo 10.5281/zenodo.10456320) is public and not used here; BIG-SPARC (arXiv:2411.13329) was not public.
**Done on 2026-12-22 with PROBES-I (SHO41):** the lean of the sharp curves toward the action's field did not show again (word NEITHER). The settling rule's word is DOES NOT REPEAT, but simulated curves show that these galaxies cannot measure it. Both words are FRAGILE and NOT REPEATED by a second fit. See `../SHO41_probes/RESULT.md`.

## Limits
Set A's results are search results. Set B is spent for this family of rules. The noise model is one of several, and real curves scatter more than it does. The second person, the red team and the checker are other agents of the same model. The Milky Way numbers were known beforehand.
This file was checked against the outputs before publication (`../SHO40_tipped_cloud/REVIEW.md`, about the version before this one); its 21 points are worked in.

Files: `s39_*.py`, `open/` (the opening under A13), `TRIALS.tsv` (2,319 rows, failures included), `DEPARTURES.md`, `BRIEF.md`, `BRIEF2.md`, lanes `D1`, `D2`, `E1` to `E7`, `W1`, `W2`, `R1` to `R7`.
Lean: `SHO39_settle.lean`, `E1_more_potentials/SHO39_E1.lean`, `R3_form_b_settling/R3.lean`, `R6_equation/SHO39_R6.lean`, each with an altered twin that must fail. Not in git, rebuilt by the scripts: `cache/`, `R6_equation/store/`, `R1_independent/fields/`.
