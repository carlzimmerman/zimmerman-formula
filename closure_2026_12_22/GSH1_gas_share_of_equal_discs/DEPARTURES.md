# GSH1 departures and open choices

1. The resolved check has too few galaxies for the frozen steps of 0.25 dex with at least 20 galaxies each. It uses steps of 0.5 dex with at least 5. Set in the program before the run; not said in the rules.
2. The resolved check moves each star mass towards the mean relation of its own sample by the share of 0.12 dex in that sample's spread, instead of using the density in both masses, for the same reason.
3. Molecular gas and a star mass per light that changes with colour are not in the rules' list of errors. They were weighed after the result was known (`gsh1_after_colour.out`, `gsh1_after_gas.out`, `gsh1_after_together.out`) and change no word.
4. The two simulated skies do not depend on a0, so their numbers are the same under both footings. They are printed twice, not pooled.
5. `gsh1_check.json` is empty by a slip (the check wrote its numbers only to `gsh1_check.out`).
6. The program, the checks on made-up speeds and the rules were committed before the frozen run (commits 021b985d42 and 68898a5e90). The computer restarted that evening while the variants were running; they were started again from the committed program. The frozen run itself had finished before.
7. Addendum A1 (WALLABY and other widths) was written after the frozen result, because the word hangs on the lean of the width rule. It changes no frozen word.
8. `gsh1_lean.py` was mended once after its commit: WALLABY's frequency stands in the table of kinematic models, not in the source table. No result had been printed before that.
9. Addendum A1 puts together a lean measured with atlas tilts (the frozen 128) and one measured with a single tilt (WALLABY), as its rules say. The two are not quite the same thing; the frozen 128 lean less with a single tilt (-0.008).
10. Addendum A2: its rules forgot that errors in the star mass of single galaxies fake part of the slope (-0.016), though GSH1's own resolved check takes them out. Found by the blind reader; both numbers are given in RESULT_A2.md. The rules also have the sign of the smearing by the beam wrong for this sample.
11. The rules of A2 quote 132 and 32 galaxies; the made-up test was still printing its last lines when they were written (both samples: planted 0 came back as 0.000, -0.06 as -0.050, scatter 0.015).
12. By its rules A2 is REPEATS and not FRAGILE. It is called FRAGILE in the result because the forgotten error, once counted, moves variant e3 to CANNOT TELL in the blind program.
13. The outside pull of the law's own action was left out of GSH1's and A2's rules without a word. It was put in afterwards (`gsh1_outside.py`, RESULT_A2.md) and changes nothing.
