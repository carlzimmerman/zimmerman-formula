# EFT1 needs: what a decisive version of this test would need that is not on disk (needs the owner's GO; nothing fetched)

2026-12-05. POST HOC lane, information only. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
Every catalogue description below is [FROM THE LITERATURE (PROVISIONAL)], from memory, not checked in this session
(no web page was read for this file); sizes are approximate.

## Why the on-disk test has no power (the forecast, `eft1_forecast.out`)

The bare law's predicted outer deficit for Chae's environmental fields is mean -0.002 dex, sd 0.006 dex: Chae's e_N
(about 0.002-0.02 in units of 1.2e-10 m/s^2) sits one to two orders of magnitude below the internal fields of SPARC's
outer points (typically 0.05-0.3 a0). Against a per-galaxy outer-residual scatter near 0.1 dex this gives |S| = 0.08-0.11
at N = 73-102. At fixed noise and field amplitudes, |S| scales as sqrt(N): 2 sigma would need of order 30,000 such
galaxies. **More galaxies of the same kind is not the lever.** The levers are (a) outer curves that reach internal
fields near e_N (very extended HI discs, low surface density dwarfs), (b) galaxies in stronger fields, and (c) a field
estimate that resolves differences between galaxies (Chae's table spread, 0.185 dex, is below its own quoted error,
0.288 dex).

## The list

| need | what it gives | where it is published (PROVISIONAL) | size (approx.) | forecast gain |
|---|---|---|---|---|
| N1. Galaxy-level neighbour mass catalogue around each SPARC galaxy | a real sum of M / d^3 (tides) and an independent vector M / d^2, beyond the group-point proxy | 2M++ redshift compilation (Lavaux and Hudson 2011, about 70,000 galaxies, K <= 12.5); 2MASS Redshift Survey groups (Tully 2015 / Tempel et al. 2016 / Lim et al. 2017); NASA-Sloan Atlas (SDSS footprint) | tens of MB each | turns PROXY TOO WEAK into a usable covariate only if the line-of-sight distance problem is solved (N3) |
| N2. Independent uniform-field estimate with its direction | a second e_N per galaxy, so the e_N error can be measured rather than assumed; the direction for a directional test (laneB_FEASIBILITY: not public) | Desmond et al. 2018-2019 gravitational-field maps (Newtonian fields of 2M++ galaxies plus large-scale structure; LCDM halo and reconstruction machinery inside, so it would need tagging); a rebuild of Chae's field from 2M++ / MCXC / NSA with the published recipe (days of work) | MB | the gain is the reliability lambda: with independent errors Chae's lambda is about 0, so any expected slope is diluted to about 0 |
| N3. Distances good to a few per cent for the neighbours | separations between non-member neighbours (the 3-D sums are now dominated by 1-2 Mpc distance errors) | Cosmicflows-4 (on disk outside the repo, distances only, read-only; about 56,000 galaxies, typical 20 % errors per galaxy, groups better) | on disk | modest; a group-averaged distance is already used |
| N4. A published disturbance / tidal-feature classification | an undisturbed cut not built from the quality flag alone; a check that tides are seen where the proxy says they are strong | deep imaging catalogues of tidal features and lopsidedness (e.g. HI asymmetry measures from WHISP, THINGS, WALLABY); the on-disk per-side tables cover 31 SPARC galaxies | small | needed for the "undisturbed" premise of the proposal; does not by itself add power |
| N5. More rotation curves that reach low internal acceleration, with environment | the actual lever (a): outer points at g_N of order 0.01 a0 | deep HI surveys of nearby discs (MHONGOOSE, WALLABY, FEAST-type programmes), a larger SPARC-like compilation (announced, of order thousands of curves) | large | hand estimate, not computed: with outer g_N about 10x lower (near e_N) the bare law's deficit grows to several hundredths of a dex for the same fields; with a few hundred galaxies and a field estimate that resolves differences, |S| of a few becomes plausible |
| N6. Members' true 3-D host distances | the local proxy uses projected distances (a lower bound on d, an upper bound on the host field); 5 members carry 96 % of sample K's predicted signal | satellite line-of-sight distances (TRGB / Cepheid where available) | small | decides whether sample K's direct comparison (2.06 sd below the bare law at the projected-distance upper bound) means anything |

## What is NOT needed

No LCDM stripping prediction is needed for the test's logic: the strong-equivalence side's prediction for the uniform
field is zero by definition, and tides enter as a free nuisance coefficient. A halo-model tidal prediction would be needed
only to grade LCDM on the tidal coefficient itself, which this lane does not do.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
