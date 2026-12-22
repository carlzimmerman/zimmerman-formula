# WFI2 departures and choices not in the frozen file

Written before any speed was read by real colour:

1. Check 2 failed as worded; corrected in `AMENDMENT_A1.md`, committed alone before its numbers. It then passed.
2. The rows use 2 draws per colour strength and 150 redraws of the sky (main run: 4 and 300), to keep them short. The simulation's redraws use strengths 0, .2, .4, .6, .8, one draw each.
3. Redraws give every host a Poisson weight of mean one. The three lines of sight of the simulation share their weights.
4. In redraws the red classes used are those of the undisturbed run (net company above 0.02).
5. Simulated satellites keep the simulation's own colour at every strength, as in WFI1.
6. "Blue star masses 0.1 dex up or down" moves the class a blue host falls in, not its isolation limit.
7. A first start of the checks hung (forked workers) and was stopped by hand; it had printed nothing.
