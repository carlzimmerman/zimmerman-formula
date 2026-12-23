# GSH1 departures and open choices

1. The resolved check has too few galaxies for the frozen steps of 0.25 dex with at least 20 galaxies each. It uses steps of 0.5 dex with at least 5. Set in the program before the run; not said in the rules.
2. The resolved check moves each star mass towards the mean relation of its own sample by the share of 0.12 dex in that sample's spread, instead of using the density in both masses, for the same reason.
3. Molecular gas and a star mass per light that changes with colour are not in the rules' list of errors. They were weighed after the result was known (`gsh1_after_colour.out`, `gsh1_after_gas.out`, `gsh1_after_together.out`) and change no word.
4. The two simulated skies do not depend on a0, so their numbers are the same under both footings. They are printed twice, not pooled.
5. `gsh1_check.json` is empty by a slip (the check wrote its numbers only to `gsh1_check.out`).
6. The program, the checks on made-up speeds and the rules were committed before the frozen run (commits 021b985d42 and 68898a5e90). The computer restarted that evening while the variants were running; they were started again from the committed program. The frozen run itself had finished before.
7. Addendum A1 (WALLABY and other widths) was written after the frozen result, because the word hangs on the lean of the width rule. It changes no frozen word.
