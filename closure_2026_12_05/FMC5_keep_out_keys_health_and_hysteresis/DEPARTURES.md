# FMC5 departures (append-only; each entry committed alone before it is used). POST HOC, information only.

## D1 (Part 4 initial profile; before any Part 4 code or run)

- **What changes.** The frozen profile delta_L(M) = 1.686 / D(z_c) x (M / M_sys)^(-1/3) from 1e-3 M_sys is already
  nonlinear at z_i = 30 for the inner shells: at M_sys with z_c = 6 the linear delta at z_i is about 0.37, and at
  1e-3 M_sys about 3.7. The Hubble-flow start would then be wrong.
- **The change.** The initial profile is cored: delta_i(M) = min(frozen value, 0.5) at z_i = 30 (equivalently the frozen
  delta_L capped at 0.5 / D(z_i)). z_i, z_c of the system's shell (where the cap does not bite) and the outer profile are
  unchanged. Where the cap bites at M_sys (the high-z_c galaxies), the system's shell collapses later than the stated
  z_c; the run prints the capped delta_i and the shell's actual collapse redshift.
- **Implementation notes (not changes).** p is solved on a fixed physical log-radius grid (400 bins) every 4 steps by
  bracketed bisection in log p, with the branch kept by continuity (the frozen hysteresis rule); the cold density on the
  grid is the shells' mass per bin, smoothed over 5 bins, with the cosmic mean beyond the outermost cold shell; the
  peculiar field is set to zero beyond the outermost shell. Units kpc, Gyr, Msun. Two processes, each a shard of the
  job list.

## D2 (Part 4 compute and softening; before any graded Part 4 run)

- **Why.** A development run of the frozen model (KA-U0, 1e10, canonical; output discarded) needed more than 4e5 steps
  (170 s, stopped at z 0.75), because inner shells reached radii far below the galaxy's scale. The full grid (246 runs)
  would not fit the lane's budget.
- **Changes.**
  1. Newtonian gravity is Plummer-softened at the galaxy's Hernquist scale a_h = 0.3 r_M (a = -G M(<r) r / (r^2 +
     a_h^2)^1.5). R_3 and 100 kpc lie far outside a_h for every system, so the measured masses are not affected by
     the softening itself; the phantom and U are unsoftened.
  2. 600 cold and 600 baryon shells (not 1200); a step cap of 3e5 (any run that hits it is flagged and its last snapshot
     printed).
  3. The grid is cut as the criteria allow: the full (v_b, p_b) grid and the log wall run on M_b = 1e10, 1e11, the
     group and the cluster. The primary point (v*(0), a0/100, S2) also runs on M_b = 1e8, 1e9 and 1e12, so the
     galaxy class at that point has all five masses; at other grid points the galaxy class is read from 1e10 and 1e11
     only, and RIGHT PHASES there means both read LAW PHASE (stated as a reduced reading). KA-U0 and T-AKEY run on all seven
     systems; 162 runs in all.
- KA-E (energy across a step) was rerun with a test-shell angular momentum (pericentre about 10 kpc) after the first
  version sent the shell through r = 0 of a point mass (energy error 2e8, a singularity of the test, not of the step).

## D3 (Part 4 angular momentum switched on at turnaround; found in the first graded runs, which are discarded)

- **What was seen.** In the first launch of the graded job list, KA-U0 read phi = 0.196 for the canonical cluster
  (below its 0.5 line). The cause is a model error, not physics: each shell carried its full angular momentum
  L = sqrt(0.2 G M r_ta,est) from z_i = 30, when its radius is about 1/7 of r_ta. The centrifugal term L^2 / r^3 then
  exceeded gravity (1.6e4 against 1.1e4 kpc/Gyr^2 for the cluster's system shell) and threw the shell outward at
  13,400 km/s; at z = 0 the system's Lagrangian mass sat inside 115 Mpc and only 20 % of the baryons had been
  captured.
- **The change.** A shell's angular momentum is zero until its first turnaround (first v_r < 0), then L as frozen (the
  tidal-torque picture: angular momentum is acquired before turnaround). Everything else is unchanged.
- **Disclosure.** The first launch was stopped after 9 runs (8 KA-U0 and one more); its outputs are discarded and every
  run is repeated under D3. The KA-U0 line itself is unchanged.

## D4 (Part 4 grid cut for time; before the affected runs)

- **Why.** The |A|-key runs take about 60 s each and the lane's four hours would be exceeded by about 30 minutes.
- **What was already seen (disclosed).** The KA-U0 rows (14, all phi >= 4) and the two canonical KA-wall rows, which
  read phi = 18.3 (1e10) and 4.8 (cluster) against the frozen line <= 0.05. So Part 4 is NO VERDICT as frozen whatever
  the rest gives, and the grid's words are would-be words.
- **The cut.** The S2 grid keeps p_b = a0/100 (FMC1's) and a0/1000 (the only p_b that meets Part 3's web line), at
  v_b = 1, 1.5 and 2 v*(0). p_b = a0/10 and a0 are dropped (both already fail Part 3's line by 1.4e3 and 1.4e5). The
  log wall keeps v_b = v*(0) only. The known-answer and twin runs are unchanged. Job ids are unchanged (dropped ids are
  skipped).

## D5 (Part 4 second cut for time; before the affected runs)

- **Why.** With the machine loaded, runs now take about 100 s each; D4's list would need about another hour.
- **Seen before this entry (disclosed):** T-sign canonical (cold mass in R_3 17.24 against KA-U0's 17.34 x the share's
  scale: does not bite) and T-AKEY canonical 1e8, 1e9, 1e10 (phi 38, 26, 17: the |A| key does not empty galaxies).
- **The cut.** The S2 grid keeps v_b = v*(0) only (p_b = a0/100 on all seven systems, a0/1000 on the four kept ones);
  v_b = 1.5 and 2 v*(0) are dropped. T-AKEY keeps canonical 1e8-1e10 (done), the canonical group and cluster, and alt
  1e10, group and cluster. KA-wall alt, T-sign alt, the fluid repeat and the log wall at v* are kept.
