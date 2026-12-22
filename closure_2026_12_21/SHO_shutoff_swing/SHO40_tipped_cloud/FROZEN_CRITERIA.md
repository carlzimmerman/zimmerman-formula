# SHO40: the tipped cloud, run once on galaxies it has not met. Frozen criteria (2026-12-21)

Committed alone, after the scripts and before any speed outside set A meets this rule. Follows Carl's decision of 2026-12-21 to look for what acts like the adopted action's field inside and like the round relation outside (SHO39, addenda A12 and A13).
Information only. No gate word moves whatever comes out. kappa = 1/2 and 0.02 stay FITTED. Footings (canonical / alt) are never pooled.

## The rule, one constant, frozen
Extra mass inside r: M_c(<r) = [nu(g_s/a0) - 1] M_b(<r), g_s = G M_b(<r)/r^2, nu(y) = 1/2 + sqrt(1/4 + 1/y). It is treated as real mass and pulls by Newton's law.
The shell at r is spread evenly in sin(latitude) between -s and s; s = 1 - w, w = 1/(1 + (t H0/0.02)^2), t = one orbit at r on the law, H0 = 67.4. 0.02 and w are those frozen in A13 for the settling rule; not retuned. Where there is no inward pull, ln(g/g_round) is set to -3. Code: `s40_core.py`.

## What is already known (not a first look)
- Found on set A, after 137 rules of this family were scored there (`SHO39_disc_equation/R7_stream_drag/NOTE.md`). On set A, clean discs: over the round relation +51 = 2.7 errors, over the settling rule +21 = 1.9 errors (`rehearsal_A.out`).
- **Set B was opened once before, for three other rules** (A13). The settling rule gained +32.8 = 2.5 errors over the round relation there. The tipped cloud is a relative of it, so a gain over the round relation on B is half expected and weighs less than a first test. **What nobody has seen is the tipped cloud minus the settling rule on B.** That is the deciding number.
- Seen for the settling rule but not for this one: set X +19.3 = 1.8 errors; 33 galaxies outside SPARC (lane R5) +1.0 = 0.2.
- 20 + 20 simulated copies of set A: if the settling rule is true, the tipped cloud loses to it by 15 +- 8 and T1 never reads BEATS; if the tipped cloud is true it wins by 19 +- 8 and T1 reads BEATS in 9 of 10.
- Outside rotation curves, done already, no part of this test: the Milky Way's pull toward its plane favours it; gas thickness and DiskMass do not decide.

## Tests. Samples, noise, freedom and errors are those of A13 (`s39_cand.py`); clean sample, a0 free, unless said otherwise
| | question | word |
|---|---|---|
| **T1** | set B: gain of the tipped cloud over the settling rule | **BEATS** if at least +9 in -2 ln L and still positive without its three best galaxies; **LOSES** if -9 or less; otherwise **LEVEL** |
| **T2** | set B: the data conditions of A12 | **FITS, NOT A THEORY** if it gains at least 9 over the better of the round relation and the action's field, and the leftover size of the action's disc effect lies within 2 errors of 0 in "clean inside" and in "beyond", in both estimators; otherwise **NOT FOUND**. FRAGILE if a footing's a0 changes that, or if the gain over the round relation is below 2 errors or not positive without the three best galaxies |
| **T3** | set B in the separately written fit of lane R1 (`s40_second.py`) | **REPEATED** if the tipped cloud is ahead of both the settling rule and the round relation; otherwise **NOT REPEATED** |
| **T4** | set X and the 33 new galaxies, gains added, never used for any choice | **SUPPORTS** if at least +9 and at least 2 errors over the round relation; **AGAINST** if -9 or less and at least 2 errors; otherwise **UNDECIDED** (expected: these samples are weak) |

**Word of the lane.** FAILS if T2 is NOT FOUND or T1 is LOSES. HOLDS AND BEATS THE SETTLING RULE if T2 fits, T1 is BEATS and T3 is REPEATED. HOLDS otherwise. FRAGILE is carried over from T2. T4 is quoted beside the word and does not change it.
Words are worked out by `s40_words.py` from the stored numbers.

Beside, deciding nothing: both footings, a second noise model, no mass-to-light gradient, no galaxies under 35 km/s, all discs, A and B together, and five relatives (a fixed loss of tilt per orbit; one opening 0.4 everywhere; the switch at 4 kpc; at 2 disc lengths; the round cloud). If a relative does better on B than the tipped cloud, that is said, and it does not replace the rule.

## Limits, whatever the word
- The rule has no action, the amount of extra mass is put in by hand, and what would tip the orbits is not known. No word here makes it a theory.
- On set A a switch at 4 kpc does nearly as well as the clock. This test is not built to tell them apart.
- If it FAILS, the settling rule keeps its word from A13 and the tipped cloud is closed for discs.

## One run
`s40_open.sh`, once. Simulated copies of set B come first, real speeds after them. Nothing is refitted or retuned afterwards. A technical repair is allowed only if a script crashes, and is logged in `DEPARTURES.md` with what had been seen. After this run no further rule of this family is tested on set B by this lane: a next idea needs new galaxies.
