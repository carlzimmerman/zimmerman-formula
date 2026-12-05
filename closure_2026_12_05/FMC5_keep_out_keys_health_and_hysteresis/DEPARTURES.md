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
