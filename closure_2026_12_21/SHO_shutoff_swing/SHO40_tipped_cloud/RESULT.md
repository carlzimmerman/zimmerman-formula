# SHO40 result: the tipped cloud on galaxies it had not met (2026-12-21)

**Word by the frozen criteria: HOLDS, FRAGILE.**
**In plain words: its lead over the settling rule did not repeat.** On set A it led by 21 in -2 ln L; on set B the two are level (-3.1), a second, separately written fit puts the tipped cloud behind (-45), and the new galaxies lean against it.
It still does better than the round relation and the action's own field on set B in the main fit, by less than 2 errors. **It is not a theory**, and nothing here supports calling it an improvement.

Information only. No gate word moves, nothing is adopted. kappa = 1/2 and 0.02 stay FITTED. Footings (canonical / alt) are never pooled.
Criteria: `FROZEN_CRITERIA.md`, committed alone in 187f32acee (on the public branch c7d2907058) before the run. One run, `s40_open.sh`. Nothing crashed, nothing was retuned.

## The words (`words_B.out`)
| test | number | word |
|---|---|---|
| T1, set B, tipped cloud over the settling rule | **-3.1 = -0.1 errors**; -15.2 without its three best; 28 of 55 galaxies | **LEVEL** |
| T2, set B, data conditions of A12 | +29.7 = 0.9 errors over the round relation (+4.7 without three), +57.2 = 1.3 errors over the action; leftovers within 2 errors of 0 | **FITS, NOT A THEORY** (FRAGILE: below 2 errors) |
| T3, the second fit on set B | -45.5 over the settling rule, -19.2 over the round relation | **NOT REPEATED** |
| T4, set X and 33 new galaxies | -20.5 = -0.6 errors over the round relation; -40.7 = -1.6 errors over the settling rule | **UNDECIDED** |

## Gain of the tipped cloud in -2 ln L (clean discs; errors from the galaxies' own scatter; without the three best galaxies)
| sample | over the settling rule | over the round relation |
|---|---|---|
| set A, where it was found (rehearsal) | +20.7 = +1.9 (+9.5) | +51.3 = +2.7 (+26.9) |
| **set B, a0 free** | **-3.1 = -0.1 (-15.2)** | **+29.7 = +0.9 (+4.7)** |
| set B, canonical / alt | +3.1 / -4.8 | +31.1 / +27.4 |
| set B, second noise model | **-9.1 = -0.4: by the letter of T1 LOSES, and the lane word would be FAILS** | +16.2 = +0.6 |
| set B, inside / beyond two disc lengths | -5.9 / +1.0 | +19.1 / +8.2 |
| set X | -9.4 (LOSES by the letter of T1) | +9.8 = +0.4 (-11.4) |
| 33 galaxies outside SPARC | -31.2 = -1.6 | -30.3 = -1.4 |
| second fit: A / B / X (errors) | +17.3 (+1.1) / -45.5 (-1.3) / -50.7 (-2.1) | +39.1 (+1.6) / -19.2 (-0.5) / -38.5 (-1.3) |

A and B together read +17.0 = 0.5 errors over the settling rule (+1.1 without three). That is set A's own lead and decides nothing.

## Simulated copies of set B (`power_B.out`, 12 per truth)
| truth | tipped over settling | tipped over round | settling over round |
|---|---|---|---|
| settling rule | -28 (-39 to -8) | -20 (-47 to +3) | +7 (-7 to +14) |
| tipped cloud | +39 (+15 to +61) | +69 (+41 to +98) | +30 (+21 to +37) |
| round relation | -42 (-57 to -26) | -52 (-70 to -29) | -10 (-20 to +2) |
| **real set B** | **-3** | **+30** | **+33** |

On the deciding number, tipped over settling, the real value lies between what the two rules would give. But real galaxies scatter two to three times more than the simulated ones: the real error on -3 is about 31, so -28 and +39 are both within 1.4 errors. **The test does not decide between the two rules.** The settling rule's own gain, +33, is what a true tipped cloud would give it and more than it earns if it is true itself.

## What decides it (written after the run; `after_B.out`, `after2_B.out`, `check_tables_B.out`; changes no word)
- One galaxy, NGC5585, costs the tipped cloud 27.8, through its innermost points: the belts leave 21, 62 and 74 per cent of the round relation's pull at 0.1, 0.3 and 0.4 kpc, and the galaxy turns faster than that. Without NGC5585 the main fit would read +24.7, the second fit still -17.7. Leaving it out is a choice made after seeing the answer, so it does not count.
- The two fits agree galaxy by galaxy (correlation 0.91). The second fit is lower mainly in UGC11820, NGC2403, ESO444-G084, UGC02953, UGC11557 and UGC08490, by 4 to 8 each.
- The numbers do not come from the grid: with tables from a second method the deciding number is -1.5 in place of -3.1; the tables differ by 0.0015 in ln g (median).
- Relatives on set B over the round relation: fixed loss of tilt +24.7, one opening 0.4 everywhere +23.0, switch at 4 kpc +15.0, at two disc lengths +17.3, round cloud -29.2. None beats the settling rule's +32.8.

## What stands
- The settling rule keeps its word from A13 (see `../SHO39_disc_equation/RESULT.md`). It is ahead of the round relation in every sample here except the new galaxies, where it is level.
- The tipped cloud's Milky Way numbers (R7's note) were outside this test and remain: it passes the 43 rows on 5 (alt 3) of nine baryon models. They rest on one galaxy, were known beforehand, and cannot make up for T1 and T3.
- By the frozen rule no further member of this family is tested on set B by this lane. A next idea needs new galaxies.

## Limits
Not a first look: set B had been opened for three relatives of this rule. The rule has no action, its amount of extra mass is put in by hand, and nothing is known that would tip the orbits. The second fit was written by another agent of the same model, not by a person.

Checked before publication by another agent: `REVIEW.md` (about the version before this one; its points are worked in).

Files: `s40_core.py` (tables), `s40_test.py` (the test), `s40_second.py` (second fit), `s40_new.py` (new galaxies), `s40_words.py` (words), outputs `*.out`; after the run: `s40_check.py`, `s40_after.py`, `s40_after2.py`.
