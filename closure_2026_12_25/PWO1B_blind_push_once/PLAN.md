# PWO1B: blind second program for PWO1. Plan, written before the rule is run

2026-12-25. Read: the frozen page only, and older lanes. Nothing of the first program.

**Round galaxies**
1. Before the hand-over: GWP14B's galaxy program (its own source, patched by `build.py` so that it writes its state at 1.65, 2.65, 3.75, 4.75, 7.25, 8.25, 10 billion years; the steps are cut to land there). Option both0=1: two shells that both still spread may meet, the literal reading of GWP14, which that lane's report calls the right one. Shells: 6,000 (1e9, 1e10, 1e11), 10,000 (3e11).
2. Hand-over (`free.c`, own code): space is cut into cells of 25 calm shells, borders half way between shells. The push's energy in a cell is the integral of W over it, with E from the calm charge inside each radius less the mean, threshold of the moment, softening 0.1 kpc. w^2 / 2 = that energy over the cell's calm charge. Direction even over the sphere, added to the motion the shell has. The energy beyond the last calm shell has no charge to go to; it is counted and printed.
3. Free stage (`free.c`, own code): shells in the mass profile of the middle of each step (predicted, sorted), each shell on its own short steps in that profile. Big step 0.001 billion years, inner step 0.04 of the time to cross its own radius. Same cosmology, ordinary matter and softening as the first stage. A shell that turns for the first time gets the sideways motion 0.35 of round speed, added at right angles to what the hand-over gave it.
4. Reading: the page's: ten radii from 2 kpc to R/2 evenly in log, and R; pull over the law with the real a0; mean over the last billion years, every 0.01.
5. Energy of round orbits: sum of m g r / 2 with the whole pull g at the hand-over, over calm charge inside R/2 (and inside R). The ratio is push's energy over it. Motion already there is printed apart.
6. Form G is put together from the same runs: delay 0 = 1.65 / 3.75 / 7.25, delay 1 = 2.65 / 4.75 / 8.25, about 3 = 4.75 / 7.25 / 10 for the three growth times.
7. s: a0 of the first stage and of W times s; the law's line with the real a0.
8. Sabotage and rows by a switch of the hand-over: none, along the radius (in or out at random), sideways only, by depth, W without the threshold.

**Milky Way**
9. `flat.c` = FDS1B's program with a hand-over added: E at the cells' faces from its own field, W per cell, shared in groups of cells to the calm bits there; then no push, no meetings. After it the step is 0.001. Shells at 3 billion years: for 3.75 and later FDS1's files; for 1.65 and 2.65 the round first stage with the Galaxy's ordinary mass 5.69e10, handed over and run on to 3 in `free.c`.
10. The fit: MWF1's, prediction = pull of the ordinary matter at p + the run's cold pull of the last billion years. Speeds at 8.122, 20 and 50 kpc.

**Order:** known answers, test 1 full strength, sabotage, s, test 3. A "no" is checked with another seed, half steps, twice the shells before it is written down.

PWO1B; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled
