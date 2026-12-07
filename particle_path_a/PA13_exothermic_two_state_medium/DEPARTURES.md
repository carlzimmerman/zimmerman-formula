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

## D2 (POST-RESULT, 2026-12-07): radial grid raised from 400 to 3200 points; K5 compares 3200 with 6400

**What happened in the D1 run.** That run is kept as `pa13_D1_run.out`, `pa13_D1_run.json`,
`pa13_twins_D1_run.json` and `run_D1.log`, with the script as `pa13_D1_run.py`.
- No halo acceleration was <= 0.
- K5 still missed: 0.115 dex against 0.002.
- K7 again passed the planted fail (0.0567, U 0.62).
- Every SPARC row read NOT EVALUABLE again. That word stands as the D1 run's word.

**Diagnosis.** This was run in a scratch script outside the repo. It used the same code with only the grid size changed.
- For B0, M-DM, Z, the pooled rms is 0.181078 at 400 points and 0.181081 at 800, 1600 and 3200 points.
- The largest grid difference in g_halo falls to 0.115, then 0.032, then 0.0065 dex at 400/800, 800/1600 and 1600/3200,
  so it converges roughly as n^-2.
- In every case the largest difference sits in NGC7793, at radii where g_halo / g_B is about 3e-5. That is the edge of
  the evacuated zone, where the escape fraction switches from 0 to 1 over a narrow range of radius.

**Change.**
- RG = geomspace(1e-3, 300 kpc, 3200) for every row, twin, control and information number.
- K5 compares 3200 with 6400 points, at the frozen tolerance of 0.002 dex.
- Nothing else changes. K1 to K7 keep their frozen tolerances, and the words follow criteria section 4.
- Any word read through this run carries the label "via D1 + D2 (post-result)".

**Disclosed.** This is a resolution change only. No tolerance, physics input or word rule moves. It is written after
two runs printed every row, so it is POST-RESULT.

kappa = 1/2 and 5.41 FITTED. Adopts nothing.

## D3 (POST-RESULT, 2026-12-07): PA12's joint gate G* replaces T2.SPARC for every PA13 row and for K6 / K7

**Request.** The coordinating session relayed a request from the outside model, passed on by the owner: port PA12's
joint gate G* into PA13 to fix K7, then re-grade half A.

**Not blind.** PA13's half-A rows were already seen in all three earlier runs: 0.172 to 0.183 dex free-Upsilon rms,
U 1.20, all information. PA12's result is also known. In particular, form B graded by G* fails its fixed-Upsilon part:
0.1195 canonical (PA12 RESULT.md:77). So G* is a gate that the adopted law does not pass on half A either.

**G\*, as PA12 froze it.** PA12 CRITERIA.md section 2 (3), code `pa12.py` lines 120-146, origin b5e208a1e3. The two
parts are joined by AND:
- T2.SPARC unchanged: free per-galaxy Upsilon, pooled weighted rms <= 0.0660 and 0.50 <= U_median <= 0.80;
- the pooled weighted rms at fixed Upsilon 0.5 (bulge 0.7, the grader's own I50 column) <= 0.0660.

The functions are copied verbatim into `pa13.py`. They are not imported, because importing `pa12.py` would load PA10's
solver.

**What changes.**
- K6 (planted pass) and K7 (planted fail) are graded by G*. K6 must pass G*. K7 must fail G*.
- Every B0 row, at zero scatter and as the Monte Carlo median, is graded by G*. The MC word needs the median free rms,
  the median U and the median fixed-Upsilon rms all inside.
- The free-only T2.SPARC word is printed beside each row.
- Form B is graded by G* beside the rows, per footing.

**What does not change.** K1 to K5, the physics, the benchmark, the 3200-point grid of D2, the twins, the information
rows and the word rules of criteria section 4:
- a FAIL word needs K1 to K6;
- a PASS word needs K1 to K7.

K5 (0.00214 against 0.002 after D2) is untouched by G*. No further grid change is made to clear it. If K5 still misses,
every SPARC word stays NOT EVALUABLE, and K7's new outcome is reported as information. Half B stays unread whatever
happens. Any word read through this run carries the label "via D1 + D2 + D3 (post-result)".

kappa = 1/2 and 5.41 FITTED. Adopts nothing.
