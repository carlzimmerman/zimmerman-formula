# FXG13 A4 departures (append-only)

## D1. Two integrator fixes before any run on the record's clusters

Both were found on a synthetic cluster in a scratch test. No number from the record was seen before them.

- **Time step.** The frozen step was 0.02 min sqrt(r^3 / (G M_enc)). It let fast shells jump across the 0.01 r_ta
  floor at the centre, and a test particle in a static well gained 9 % in apocentre. A Courant limit
  0.02 min(r / |v|) is added; the static-well error falls to 0.9 %.
- **Enclosed mass.** Shells are now sorted by their true r, not the floored r. Ties at the floor flipped each shell's
  enclosed mass from step to step.

## D2. Information brackets added (in no word)

- mu = 10 per Mpc on the five KiDS clusters: a push weak enough that the shell code stays valid.
- K3 convergence: the outermost post-pericentre shell, and the 90th percentile, at 1500 / 3000 / 6000 shells.

## D3. K3 fails as frozen

- The outermost shell that has passed pericentre is at 0.624 r_ta (frozen line 0.364 +- 10 %). The run therefore
  exits 1.
- The statistic is a tail of a few shells, kicked by energy exchange at centre crossings, a known artefact of 1-D
  radial shell codes. It falls with the shell count: 0.624 / 0.558 / 0.464.
- The bulk sits at the record's splashback: the 90th percentile is 0.362 / 0.343 / 0.335 r_ta.
- The enclosed fractions that enter the words move by about 0.02-0.05 between 600 and 3000 shells (synthetic test).
