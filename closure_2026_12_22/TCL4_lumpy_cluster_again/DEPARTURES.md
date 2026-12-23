# TCL4 departures from the frozen page (ed614c371e)

- **Two readings of the page, fixed in the program before any run (f709cdab7d):** "their neighbours" means one block to each side along the three axes in turn, corners included; the coarse runs are also read round the body in the log, which decides nothing.
- **Seen before the full runs:** the coarse runs of seed 11 (points eight times heavier, no vote): without a push +1.55 (X-COP like) and +1.60 (CLASH like) round the body, with it -1.01 and -1.06.

## D1. One voting run never got a clean core: a fifth try with the fine part laid where the body really ends (written before that try)

- **What happened.** X-COP like, start 14, alt, 2 Gyr: in four tries, each with a larger fine part, the core was in heavy points (share 1.00, 0.99, 0.94, 0.87; line 0.02). By the page none of them counts. Their k_run, printed as the page asks: +0.18, +0.15, +0.17, +0.16. The program then stopped, so the last two voting runs, the same start without loss on both footings, were not made. (The first commit of this page, 1606b055eb, spoke of one missing run; there were two. Corrected before either was read.)
- **Why.** At redshift 2 the heavy ordinary body starts in the densest cold lump of the moment. In this run that is a small lump which ends 16 to 18 Mpc from the middle, not the main cluster (4 Mpc from the middle, 22 Mpc from the body). The larger fine parts were laid round the main cluster and hardly reached the body's lump.
- **What is done.** The page says: the fine part is made larger and the run is made again. It names no number of tries; four was the program's. The fifth fine part is the fourth one plus every block whose matter ended within 3 Mpc of the core in any of the four tries, and the neighbours of these. The missing runs are made with the first fine part, and larger ones if they need them. `tcl4_d1.py` does both. In `tcl4_grid.py` only the number of tries changes, from four to five.
- **The run without loss on alt, same start,** went the same way: tries one and two had a heavy share of 1.00 and 0.91 (k_run -0.71 and -0.75, not counted). Traced back to the start, only 29 to 47 per cent of that core's matter comes from blocks that are fine in the third and fourth part, and all of it (1.000) from blocks that are fine in the fifth. So the third try was stopped before its end, the fourth was left out, and the fifth fine part was used at once. (The stopped try had printed the ratio round the body as it went, 0.30 at the last line. This paragraph was written before the run with the fifth part, but not committed before it.)
- **If the fifth try has no clean core either:** alt is NOT EVALUABLE by the letter (this holds for each of the two alt runs); what start 12 alone gives is printed and has no vote.
- **Seen before this was written:** every other voting run, the four tries above, and a check of the largest clumps of all runs (next point). So D1 is not blind.

- **What came of it (added after the runs).** The fifth try at 2 Gyr: heavy share 0.000, k_run +0.03, counts. The run without loss on alt with the same fine part: 0.000, -0.97, counts. The run without loss on canonical was clean at its first try: -1.42.

## D2. After the fact, no vote: is the body in the main cluster?

- Often it is not. With the push several clumps of about the same mass live side by side, and in some voting runs the largest one is not the one that holds the body.
- So the largest clumps of every run are read as well (`tcl4_clumps.py`): cold mass within 100 kpc against the law, once fed by the ordinary matter that is there in the run, once by a full real body put there by hand. It changes no word.
- **Added on the review's word:** `tcl4_places.py` tries every cold point of the voting runs as a centre and gives the plain mass within 100 kpc beside that of real clusters. The table on the result page comes from it, since `tcl4_clumps.out` also counts the tries that do not vote.

## D3. After the fact, no vote: heavier stars in both kinds of cluster

- The frozen row "stars twice" is TCL1's: stars doubled in the X-COP clusters, all ordinary matter 1.2 times in the CLASH ones. The blind second program doubles the stars in both, which is harsher. `tcl4_extra.py` reads it that way too, and works out how far the runs could rise before SHUT ends.
- The number "momentum" in `tcl4_grade.out` is the total itself and says nothing (TCL3, D8). `tcl4_momentum.py` reads the change.

Termination line: TCL4; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
