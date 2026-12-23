# TCL4 departures from the frozen page (ed614c371e)

- **Two readings of the page, fixed in the program before any run (f709cdab7d):** "their neighbours" means one block to each side along the three axes in turn, corners included; the coarse runs are also read round the body in the log, which decides nothing.
- **Seen before the full runs:** the coarse runs of seed 11 (points eight times heavier, no vote): without a push +1.55 (X-COP like) and +1.60 (CLASH like) round the body, with it -1.01 and -1.06.

## D1. One voting run never got a clean core: a fifth try with the fine part laid where the body really ends (written before that try)

- **What happened.** X-COP like, start 14, alt, 2 Gyr: in four tries, each with a larger fine part, the core was in heavy points (share 1.00, 0.99, 0.94, 0.87; line 0.02). By the page none of them counts. Their k_run, printed as the page asks: +0.18, +0.15, +0.17, +0.16. The program then stopped, so the last voting run, the same start on alt without loss, was not made.
- **Why.** At redshift 2 the heavy ordinary body starts in the densest cold lump of the moment. In this run that is a small lump which ends 16 to 18 Mpc from the middle, not the main cluster (4 Mpc from the middle, 22 Mpc from the body). The larger fine parts were laid round the main cluster and hardly reached the body's lump.
- **What is done.** The page says: the fine part is made larger and the run is made again. It names no number of tries; four was the program's. The fifth fine part is the fourth one plus every block whose matter ended within 3 Mpc of the core in any of the four tries, and the neighbours of these. The missing run is made with the first fine part, and larger ones if it needs them. `tcl4_d1.py` does both. In `tcl4_grid.py` only the number of tries changes, from four to five.
- **If the fifth try has no clean core either:** alt is NOT EVALUABLE by the letter; what start 12 alone gives is printed and has no vote.
- **Seen before this was written:** every other voting run, the four tries above, and a check of the largest clumps of all runs (next point). So D1 is not blind.

## D2. After the fact, no vote: is the body in the main cluster?

- Often it is not. With the push several clumps of about the same mass live side by side, and in some voting runs the largest one is not the one that holds the body.
- So the largest clumps of every run are read as well (`tcl4_clumps.py`): cold mass within 100 kpc against the law, once fed by the ordinary matter that is there in the run, once by a full real body put there by hand. It changes no word.

Termination line: TCL4; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
