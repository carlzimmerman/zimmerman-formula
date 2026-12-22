# MBF2 departures from CANDIDATES.md

D1. **Outer radius 2 Mpc, not 3 Mpc.** With mu_K = 0.1 per Mpc the static solution with phi = 0 at 3 Mpc oscillates and
gives a negative total charge density near 2.1 Mpc for 1e10 Msun (the mu_K^2 psi term with a Dirichlet edge). At
2 Mpc the static held density exceeds rho_bar everywhere, for both masses, footings and mu_K values, so every graded run
uses R_out = 2 Mpc (Nr chosen to keep the 3 Mpc grid's d ln r). Test runs at 1.5, 3 and 6 Mpc (runs_test/) are kept as
the control on this choice.

D2. **The breakdown seen in the first tests was a solver tolerance, not a singularity.** The first runs stopped when the
hold constraint's Newton residual did not reach 1e-10 (relative); the stalled residuals were 1e-10 to 3e-10. The
tolerance is now 1e-8 with a backtracking line search and up to 60 iterations, and a failed step is retried with dt
down to 1/64; a run that still fails is reported as failed with its time. With this, the runs pass through the moment
the clock's stream reaches the inner region (one 6 Mpc test passed even with the old tolerance). The early runs are
kept in runs_old_code/ and runs_test/ and are not used in the tables.

D3. **A third starting state, held_sphere (grid B).** The boosted_held start of CANDIDATES puts the place where the
at-rest clock meets the held charge near the outer edge, so the time at which the law is lost scales with the outer
radius (measured: about R_out / (2w)). To see the late-time state inside 10 Gyr, grid B starts with the held charge at
rest with the body inside 300 kpc and the at-rest clock (rho_bar) flowing round that sphere outside. Inside 300 kpc this
is the static law exactly (Gauss), so the graded radii start at f = 1.

D4. **Early stop and the t column.** A run stops early when every graded f_avg is below 0.5 and has moved by less than
0.02 over 1 Gyr ("stripped and steady"); its rows get t_Gyr = steady. A run that reaches 10 Gyr gets t = 10 (or
steady by the CANDIDATES rule plus a front that has stopped moving). A failed run reports the time of its last good
output.

D5. **Points inside the held core are nan,** as stated in CANDIDATES (1 kpc for both masses, 3 kpc for 1e11). After
stripping, the f left at the graded radii (about 0.25, 0.05, 0.015 at 3, 10, 30 kpc) is the core's held charge, which the
inner boundary keeps by assumption; the true remainder outside the core is that or less.

D6. **Compute.** Concurrency was capped at 6 workers on the coordinator's request part-way through; grid A was trimmed to
mu_K = 0 in full plus a mu_K = 0.1 subset (230 and 46 km/s canonical, 230 km/s alt, both starts); the other mu_K = 0.1
combinations were not run. Grid B was cut to the threshold-locating speeds. Snapshot files (*_snaps.npz) stay local
and are not committed (about 50 MB); every committed number comes from the json and log files.

D7b. **Unheld runs with w > 0 stopped at 1 Gyr** by the same early-stop rule (f about 0.01, unchanging). Their rows
carry t = 1, not steady; the w = 0 unheld runs (10 Gyr, f <= 0.13) bound them, since motion only lowers the infall.
The 600 km/s stalls are listed in RUN_STATUS: the last Newton residual was about 1e-8, at the tolerance, so they are
numerical stalls, not shown singularities.

D7. **The mutation** runs with w = 0 and w = 230 km/s (boosted_held, 1e10, canonical) started on the earlier code
(tolerance 1e-10); the mutated coupling changes f at once, so this does not matter for its purpose.
