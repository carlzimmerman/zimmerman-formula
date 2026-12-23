# LHL1: what differs from the frozen page

2026-12-22. Nothing here was changed after a score had been seen, unless it says so.

- **D1, times.** The criteria say 23:40 and addendum A1 says 23:57. Both were typed ahead of the clock. The commits hold: 23:36:41 and 23:53:26.
- **D2, a slip found by a known answer.** The first version of `lhl1_simba.py` had the critical density of the universe too small by 10,000, so the halo radii were wrong. The line that compares Simba's own mass at 500 times critical with the fitted profile showed it, before any speed of a Simba satellite was printed. Mended; that line now reads 0.995.
- **D3, range of t.** The scores run the five speeds t = 0, 0.5, 1, 1.5, 2 and draw a smooth curve through them, clipped to -0.25 to 2. The page allows -0.5 to 2. The only t below 0 that is used is source C's -0.11.
- **D4, which distance.** A lost galaxy is weighted by q at the distance of the pair, as frozen, also in the 5 of 100 cases where it belongs to a third galaxy's halo.
- **D5, the table of factors is not flat enough.** WFI15's table comes from all companions down to light ones. For galaxies as heavy as the pairs' the lost ones are slower than the others by the same factor at every distance: 1.77, 1.89, 1.82, 1.74 in the four bins, against the table's 1.79, 1.73, 1.50, 1.24. So far out t = 1 is a little less than "as fast as the others". Few lost ones sit there. The table stays, as frozen.
- **D6, rows added without a vote:** "only the count mended", "none of them", a joint count for one clock with clusters and heavy galaxies (`lhl1_joint.py`), the after-the-fact file `lhl1_after.py`, and addendum A1.
- **D7, a flaw of the frozen page.** Source C has a veto. It should not have one. What the scores need is how fast galaxies move in ordinary halos; C reads the real sky. If a clock pushes galaxies apart in the real sky, it slows the faint companions too, and C then reads slow for that very reason. The veto is applied all the same, because it was frozen; the page says what the words would be without it.
- **D8, the scoring program changed after its first commit** (84c7b384c6 to b8908c1294): the step `score` was added, and the pairs without lost galaxies are written once instead of five times, because t does not touch them. No score had been read.
- **D9, check (e).** The wrong twin was run for the clock that is soft where it is held at 5 and 6.3 per Mpc and for no clock, not for every clock, to save time.

Termination line: LHL1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
