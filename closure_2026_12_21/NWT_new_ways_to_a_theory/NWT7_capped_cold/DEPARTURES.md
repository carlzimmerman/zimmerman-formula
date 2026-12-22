# NWT7 DEPARTURES

- **D1 (after the G13a grid was seen).** The word is NO SPEC only because the frozen grid jumps from 30 to 100: G13a goes from +3.6 / +2.8 to
  -2.1 / -2.9 between them, so it crosses zero in the gap. The one finer scan the criteria allow was run there (`core` at 40, 50, 60, 70,
  80). It is FITTED and does not touch the word.
- **D2.** The criteria run step 2 only after SPEC FOUND or PARTLY. The word is NO SPEC, so step 2 has **no word**. Its rows were still computed
  at the walls of the fitted scan and are given as information.
- **D3.** The frozen MUTATE (cold mass x 0) returns the law alone and exits 1, but it cannot change a word that is already NO SPEC. It
  empties the fitted window instead, which is what the check tests. A second twin, `MUTATE=line` (G13a's line 2 replaced by 3.3),
  shows that the graded word can move; it also exits 1.
- **D4.** `phase` arms (cause C2) were run only with the `core` layout. Walls 0.1, 0.15, 0.2 rho_crit at log M_b 10.75 were chosen from the
  speed ratio of clusters to galaxies so that clusters land near the fitted window.
- **D5 (before any number was kept).** The first G13a job crashed while saving its log: LFX1's code reuses the same log key. Key renamed,
  no formula touched, cache restarted from empty.
- **D6.** An attempt to break the scan was chosen at 60 rho_crit, the middle of the gap, before the scan was seen.
- **D7.** G10a costs nothing to run, and its first version also printed walls from 5 to 80 and `phase` walls from 0.03 to 300. All of them passed
  (0.0541 to 0.0570). The list was cut to the values used in the other rows before the result was assembled; none enters the word.
