# NWT26 DEPARTURES (after CANDIDATES.md, f077c2ba95)

- **D1, wave check redone at 50 digits.** The first scan used the reviewer's double-precision matrices. With E^(n-2) up to 1e30 they returned
  nonsense (growth up to 1e15). The constraints are now eliminated by hand and the roots taken at 50 digits, with a direct sign check of the kinetic
  form; 30 cases per pair. Every pair above its background bound now gives at most 0.998 of clumping. No word depended on it.
- **D2, section 3b added after the scan was seen.** It asks how sharp the word is: powers between the frozen ones, and lambda's own growth
  recomputed. **It finds that the stored 1.4 per cent comes from a run that has matter only and lets clumping start at a = 1.6e-8.** The frozen
  file orders that number ("as in NWT9R"), so the word uses it. The result says what changes without it.
- **D3, a guess corrected.** The script's expected word was set to growth before the scan; the scan gave discs.
- **D4.** A bug before any result: the source was read beyond the end of the solution. Clipped to zero there.
- Reaches for 1e10 and 1e12 Msun, start at a = 1/3000, web field changes and lambda 1.3e-3 were run on n = 8 and 10 or on the nearest pair,
  although nothing passed, because the miss is so small.
- n below 12 but not even (6.25 and so on) is information only and outside the frozen grid.

After the independent review (`../NWT26R_blind_review/REVIEW.md`, 44e445fa70, CONFIRMED WITH CORRECTIONS):

- **D5, D2's explanation was wrong.** D2 names missing radiation and an early start as the cause of the stored 1.4 per cent. The larger cause is an extra pull
  of 2e-3 that SHO30's "law off" run keeps (`sho30.py:176`) and that acts together with lambda. My matter-only match was a coincidence. The label in `nwt26.out`
  section 3b ("as in SHO30's run") carries the same mistake; script and output are left as run, since no number there sets a word.
- **D6, corrected values.** Lambda's own growth is 0.64 / 0.71 per cent at k = 0.05 and 0.56 / 0.63 at k = 0.2, not 0.66 / 0.74. The open frozen powers do not change.
- **D7, a premise carried without rescaling.** CANDIDATES.md says the clock makes K = 3H inside galaxies, from NWT9. That was computed at lambda 8.1e-3. At the 9.2e-4 used
  here the shift is about nine times larger (10 / 13 per cent). The tests survive it (NWT26R). CANDIDATES.md is not edited.
- **D8, wells.** I called the broken bound a loss of positivity and possibly fatal. It is a negative mass term, not a ghost, and the review found no growing wave in still,
  round wells.
- **D9, not disclosed before.** The result did not say that the lens sample's redshift can close the window, nor how wide the windows are.
- **D10, two words.** The frozen word is unchanged. The second word is post hoc and does not replace it.
- Corrections disputed: none.
