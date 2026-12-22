# HFL3: departures from the frozen criteria, and what went wrong on the way

1. **The programs were committed after the first prediction, not before.** The commit of `F.json` and the programs failed because another session held the shared git index, and the prediction had been started in the same command. Nothing was changed in between: `F.json` was last written at 10:00:24 and
   the programs at 09:54 to 09:58, the outputs at 10:03:01, all before the commit 2b260dec62, which says so. The frozen criteria themselves were committed alone, earlier (38cf631a47).
2. **Not fully blind repeat of the present field.** A new agent sees the titles of recent commits. The title of d708de7924 carried the all-red pair of the present field, and the agent said so. Titles carry no numbers from here on until the repeats are done.
3. **Ranges for the light profile, the seen light and the outer light are taken as ratios at a factor of 1.** No tables exist for those cases with a rounder outer light. The criteria did not say this.
4. **The agent that set the factors read one source through a web summary** (the two-part shape fits, arXiv:1108.6086) and chose some widths itself; it says so in `shape/NOTE.md`. It also found the misprinted curve.
5. `hfl3_rest.py` and `hfl3_turn.py` were written after the numbers were known. They decide nothing. A first version of `hfl3_rest.py` gave the round reading only its visible round signal; it was corrected before anything was written from it.
6. The meaning of P ON THE NUMBER in the criteria ("makes the measured stretch from visible matter alone. That is one test passed") asks for two columns as well. On alt the two programs differ there, so on alt it is NOT SETTLED.
7. The brief for the repeat gave the bracket for the mass inside a bin as "half the bin"; the frozen one is 0.1 dex (HFL1). The repeat gives both.
