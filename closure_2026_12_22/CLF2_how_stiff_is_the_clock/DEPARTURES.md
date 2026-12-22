# CLF2 departures

- **D1. A bug in control 2, found by its own FAIL.** The first run of the tail check failed at all 12 rows. The shooting took a clock field that was already positive at the halo's edge for one that never crosses zero, and so found the wrong solution. Fixed in `clf2_ceiling.py`; the line (10 per cent) was not touched. A second method (`clf2_grid.py`, Newton on a grid, no shooting) was added and agrees on the ceiling to 0.01 per Mpc.
- **D2. Control 2 still fails at 25 and 40 per Mpc** (12 and 23 per cent, both footings): the body is no longer small against 1/mu_K, and the linear tail is too weak. These rows are printed and read nothing; the lane's word uses mu_K up to 3.5. The grid method did not converge for a few rows at 1e11 Msun and says so.
- **D3. Cut (i), made precise before any fit.** With a tail every disc has a pull in every draw. A disc is taken out if the median of the total pull is above the line over CLF1's covered draws or over all draws. With no tail this is CLF1's cut exactly.
- **D4. Extra rows.** The second program was also run at 6.3 (the criteria ask for 0 and for 2). The splits by surroundings (`clf2_fit_k1_m*_split_*.out`) were written after the fits were seen and do not vote.
- **D5. Calibration** at mu_K = 2, the largest grid value up to U, run per cut in separate files.
- **D6. Three proofs of `CLF2.lean`** did not compile at first (function goals left by `convert`); rewritten, statements unchanged, both files compiled again.
- **D7. Mocks** use thickness 0.2 and 40 repeats, as in CLF1 part C.
- **D8. Added 2026-12-22, from CLF4.** The bend used in step 3 is that of a galaxy held in place. For a galaxy that is free to fall it does not apply; see the note at the top of RESULT.md.
