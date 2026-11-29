# NED2 AMENDMENT A2 (POST HOC: written after the search, on seeing 130 survivors; sets no frozen label)

kappa = 1/2 FITTED; not theory closed. Adopts nothing.

The frozen gates read 130 formulas as SURVIVOR PENDING AUDIT on both footings. Every one contains the baryon density
(rb or db) and 127 of them carry a negative power of rb. That label stands as frozen. A survivor is a candidate to
audit, so this amendment defines a first audit pass, written before it was run. It adds four checks the frozen gates
did not include. They are post hoc and are reported beside the frozen label, never in place of it.

Why these four (what I saw in the survivor list before writing them):
- the survivors pass W1g in the lowest gas bracket (B1 low) while their settled surface is read on the reference
  layout's baryons, which are 8 to 40 times denser: two different density fields in one pass;
- a key with a negative power of rb is soft where baryons are thin, so it may be stiff inside the galaxy itself; the
  frozen W1g for these keys starts at 30 kpc (SLR2b's soft region) and never looks inside;
- the forest edge was read on a grid with 9 % steps, and several windows are 0.1 dex wide;
- a key that falls with the cosmic mean density may already be soft on the mean background today.

Checks (per footing; a candidate passes the audit pass only if one configuration meets all of R, A, B and C):
- **R, fine grid.** The settled-surface rows H7/H9 and H8rc are read again on 3,000 log radii from 0.02 to 3 R_fold.
- **A, one density field.** W1g must hold in bracket B2, the reference layout's baryons, the same field the surface
  rows read.
- **B, inside the galaxy.** The key must be soft (F <= 7.08 / 5.62, MK1's SPARC ceiling) at SPARC's measured mean
  baryon density inside R_last, at its 16th, 50th and 84th percentile (2.20e-4, 6.85e-4, 2.65e-3 Msun/pc^3; computed
  by SLR2b from the SPARC files, N 175), for point masses 1e9, 1e10, 1e11 Msun at z 0, the radius taken from the
  density; state quantities from the layout's closed forms, the history quantities as old.
- **C, the mean background late (SV5's T0.2, sheet row H5).** On the mean background the stiffness may fall below
  2 pi / (1 Mpc) only at z <= 0.75 and below 2 pi / (3 Mpc) only at z <= 0.25, the candidate credited with the soft
  floor F_soft as in the growth rows.
- **E, Solar System (reported only, never decisive).** F at the probe with the solar wind's density at Saturn
  (1.62e-3 Msun/pc^3, FROM MEMORY in SLR2b's table, PROVISIONAL) against 6.22e3.

Also reported: the shuffled-gate null regrouped by which two regime blocks carry the SOFT requirement, because the
frozen summary showed that swapping the two stiff lines among stiff blocks leaves the count unchanged.

Implementation: `ned2_core.grade` gains three optional inputs (fine grid, a single bracket, extra soft probes) that
change nothing when absent; `ned2_audit.py` -> `audit.out`, `audit.json`. The frozen run's outputs are not regenerated.
