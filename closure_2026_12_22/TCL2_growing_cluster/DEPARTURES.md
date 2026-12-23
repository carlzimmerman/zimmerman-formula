# TCL2: what differs from the frozen page

2026-12-23.

- **D1.** Before the known answers were run I timed three clusters (X-COP like, canonical, j 0.2, history 0.4: no push; no loss; tau 1 Gyr) and saw their numbers. No setting was chosen by them.
- **D2, resolution.** The first settings missed two known answers: the ball turned round 0.53 per cent early (line 0.5), because the earliest steps were too long, and one run without a loss moved by 0.21 with twice the shells. The standard became 24,000 cold inner and 8,000 outer shells (total), half the step, and at most a hundredth of the expansion time per step. Then all known answers held. The grid was run only after that.
- **D3.** The rows "0.001 for 0.003" and "twice the shells" were run in parallel by a helper outside the lane; the same function and files as in `tcl2_grid.py`.
- **D4, an open end of the frozen page, named by the blind program.** WINDOW has no lower line: a model that gives far too much mass would also read WINDOW. It did not matter; no run gives too much.
- **D5.** Row 300 kpc: four of the 16 CLASH clusters have no point beyond 200 kpc and are carried outward by OFC1's loader.
- **D6.** The sabotage uses a limit of 1e9 where the page says 10 (the blind program used 10; same word). k_run at all radii is printed for one case per loss time, not for every case; the stored runs hold them all.
- **D7, after the first page.** The first version of `RESULT.md` (59cc5de1cf) said "on the law or below it" for all round clusters and did not say that part of its yardstick was out of reach. The review found both. No word changed.

Termination line: TCL2; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
