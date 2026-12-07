PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA13 departures (append-only; each committed alone before use)

## D1 (POST-RESULT, 2026-12-07): the remaining halo mass is integrated directly, not formed by subtraction

**What happened in the first run.** The first run is kept as `pa13_first_run.out`, `pa13_first_run.json`,
`pa13_twins_first_run.json` and `run_first.log`, with the script as `pa13_first_run.py`.
- K1 to K4 and K6 passed.
- K5 failed with 286 dex: 48 of 89 galaxies had g_halo <= 0 at some data radius.
- K7 passed the planted fail (0.0560, U 0.62), so a PASS word could not be read either.
- By section 4 of the criteria, every SPARC row read NOT EVALUABLE. That word stands as the frozen word of the first run.

**Cause (diagnosed from that run's printed numbers).** At B0 the inner medium is almost fully evacuated: at 1 kpc the
median k is about 1.2e3 and the median f_esc is 1. Criteria section 2 forms the remaining mass as M_NFW(analytic) minus
the deficit integrated on the grid. When the deficit equals the NFW mass to grid accuracy, that difference is a
cancellation between two nearly equal numbers. It came out negative or at round-off size, and the log of the
acceleration broke. This is a numerical fault of the chosen formula. It is not physics. Criteria section 2 fixed the
formula only so that sigma x 0 returns D exactly.

**Change (fixed before the second run, not tuned to any number).**
- On the same grid RG, M_f,grid(r) = (4 pi / 3) rg_0^3 rho_f,0 + cumulative trapezoid of 4 pi r^3 rho_f in ln r, and
  M_NFW,grid(r) is built the same way from rho0.
- At the data radii, M_f(R) = M_NFW(analytic, R) x [M_f,grid / M_NFW,grid](R), with the ratio interpolated in ln r.
- The ratio is a ratio of positive integrals, so it cannot go negative. At sigma x 0 the ratio is exactly 1, so K1 still
  holds exactly.
- Nothing else changes: physics, benchmark, trust checks K1 to K7 with their tolerances, twins, rows, words and
  information rows are all as frozen.
- The words of the second run are read under the same rules. RESULT.md reports both runs.

**Disclosed.** This departure is written after the first run printed every row (B0 Z rms 0.17 to 0.18, U_median 1.20 at
the grid top). It is POST-RESULT. It can change K5's verdict and the row numbers, so any word read through it carries
the label "via D1 (post-result)".

kappa = 1/2 and 5.41 FITTED. Adopts nothing.
