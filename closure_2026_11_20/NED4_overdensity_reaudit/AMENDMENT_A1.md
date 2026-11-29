# NED4 AMENDMENT A1 (written after sealing, while coding; the shell runs had started, nothing was graded or read)

kappa = 1/2 FITTED; not theory closed. Adopts nothing.

Implementation points the sealed criteria left open. No field, margin, window or label of this lane had been seen.

1. **Threshold refinement.** Each formula is graded on the default grid (0.1 dex in X_c), then again on a grid of
   0.005 dex within 0.3 dex of each best coarse threshold (one for no TA, one for TA, one for the 0.9 bracket). The
   larger of the two margins is kept. Reported windows of the simplest members use a 0.005 dex grid within 1.2 dex.
2. **Turnaround radius of the N1 layouts** is read from the run's own R_ta series at z 0.3 (FLD1's definition:
   the largest radius of a shell with v <= 0); of the N2 layouts, at the interpolated z 0.3 snapshot. For the
   deliberately wrong layout (radii doubled) R_ta is doubled with it.
3. **Measured-gas brackets.** M1's variants pair the three normalisations with each N1 variant; M2's with levels L1
   and L2. A bracket's margin in any run is the largest over the three normalisations.
4. **K-CAL** labels are read in each bracket's base layout (central normalisation for M1, M2) on the default grid,
   without TA; the margin and noise beside them are the surface margins of section 3.
5. **Snapshots of the N1 half-step run** are taken at the first step after the snapshot time, as in NED3's N1 runs
   (at most 0.5 Myr late). The N2 ladder interpolates.
6. **The smoothed-density comparison** (reported, no line) uses delta_b on 200 log radii from 0.3 to 3 R_fold at the
   eight probes.

Nothing else changes.
