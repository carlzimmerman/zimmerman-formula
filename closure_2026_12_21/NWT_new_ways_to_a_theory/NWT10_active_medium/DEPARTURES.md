# NWT10 departures from CANDIDATES.md

1. **D5 narrowed (after the first run).** CANDIDATES grades "random or eddying motion at speed u". The script grades motion on the
   scale of the disturbance (u >= w, or 2/3 w in the kindest reading). Eddies smaller than about 1/8 of that scale could turn fast enough at 8.5 km/s, so
   D5 as computed does not cover them. They are counted with D7 (built-in micro-gyroscopes) in the open remainder. This weakens the scope
   of the word; it does not change it under the frozen rule, which grades D5 on its own number.
2. **Four-coordinate family added** to the "search with five coordinates" of S1: probe, hill pair, one ordinary spring. Five were not
   run; four already show a steeper rise (about rate^4), so more coordinates can only strengthen "no ceiling".
3. **After-checks** in `nwt10_after.py`, written after the word: matrices rebuilt in 50 digits, all 54 cells, late stirring, tuning.
4. **N3 does not decide anything.** T5 turned out too weak to close the non-linear route for a medium that moves itself. It is printed and
   named as open. The frozen rule did not count it, so the word is unchanged.
5. **A driver missing from the frozen list:** a medium in full circular rotation about the galaxy reaches the rate in 32 of 54 cells. It is bound to
   the galaxy, not a medium at the mean density, so it belongs to N4. Noted, not graded.
6. The Lean twin was compiled twice: in the first version one altered statement went through only by leaning on another failed one.
   It was altered differently; now all ten fail. An unused hypothesis was removed from `residence`.
7. The first run passed all checks and is kept as `nwt10_FIRSTRUN.out` (identical to `nwt10.out`). In the MUTATE run control C1 is
   skipped (7 checks), since it compares with NWT1's true mean density.
