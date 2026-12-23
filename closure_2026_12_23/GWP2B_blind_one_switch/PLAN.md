# GWP2B: blind second program, plan. Written before any run of this folder

2026-12-23. Read: the frozen pages of GWP2 and GWP1; the folder GWP1B (another blind reader's programs and result). Nothing else of GWP2 or GWP1. **Not blind to:** GWP1B's coarse, hard-switch probe (it is quoted on the frozen page).

Copied from GWP1B: `shellx.c` (now `shell.c`), `modelx.py` (`model.py`), `gal.c`, `galrun.py`, `galgrade.py`, `score.py`, `known_s.py`.

Changed:
1. `shell.c`, `gal.c`: new loss form l2=3, now the default: each shell loses its motion against the common motion at rate F/tau, F = 1/(1+(s/s_c)^8), with or without a push; the same F multiplies the push. The sideways motion loses at the same rate, once a shell has passed the centre, as before. l2=0 (everywhere) and l2=2 (hard switch) are kept for the known answers.
2. `gal.c`: half-mass radius of the ordinary body 11 kpc at 3e11 Msun (it was 8 for all above 3e10), following the series 2, 4, 8. The frozen page of GWP2 does not say which radius; the task says "scale radius 11 kpc". Both readings are run if the row is needed.
3. Paths, file names, and which runs are made.

s, bodies, histories, limits, reading radii: GWP1B's, unchanged.

Resolution: clusters 20,000 + 4,000 shells, step 0.05 (voting and control); 40,000 + 8,000 at e 0.4 as a row; 8,000 + 2,000, step 0.1, for probes without a vote. Galaxies 4,000 shells at 1e11 and 3e11, 2,500 at 1e9 and 1e10; row with 5,000 at 1e9.

Words: section 3 of the frozen page, graded by `score.py` and `galgrade.py`. A cluster row counts only if the control reads FITS on it.
