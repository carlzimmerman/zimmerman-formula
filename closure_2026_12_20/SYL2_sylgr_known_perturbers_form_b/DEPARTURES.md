# SYL2 departures

## D1 (2026-12-20, committed alone, before any valid form B number of this lane exists)

**What the first run showed.** `syl2.py` (commit c018093d0d) ran once. Its halo-field half is
sound: K1 reproduces the source's sweep for the ten closest clusters to four decimals, K2
reproduces the source's flyby (-0.0482 without the kick, -0.6809 with it), K7 passes. Its form
B half is **void**: the script converted a0 to field units twice (the PSR1 module's `A0` is
already in (km/s)^2/kpc), giving a0 about 3e13 times too large. That number enters only the
continuation of the field beyond the tabulated box and the upper-bracket factor 1 + a0/|g|, so
every FB-A bend, factor and word of that run is meaningless, and K3 failed as a consequence.
The outputs are kept as `syl2_run1_void.out` / `.json`. No FB-A number of that run is used.
The flyby lines in FB-A use neither quantity and stand.

**Changes, fixed now, before the corrected run.**

1. **Unit fix.** a0 is taken from the PSR1 module as it is.
2. **Refit confirmation brought forward.** In the halo field the generous no-refit statistic is
   led by the Magellanic Clouds (LMC -2.50, SMC -0.53 degrees): a distant mass that changes the
   whole orbit smoothly, which the criteria already say a refit absorbs and which cannot be a
   word without the refit. The confirmation the criteria require is therefore run in the main
   run, by this rule: for every object whose no-refit share f is at least 0.10 in a field and
   bracket, and for the ten clusters with the largest no-refit bend there, the nodes'
   displacement in the four observables (phi2, both proper motions, radial velocity, each read
   against the unperturbed track at the node's own phi1) is added to the noise-free sample at
   the 105 members' phi1, the recipe's fit is run in the smooth field with SYL1's bounds and a
   warm start, and the bend of that sample minus the bend of the unperturbed sample is the
   object's **refit bend**. Displacements larger than 0.5 degrees in phi2 are scaled down to
   0.5 degrees before the fit and the result scaled back (the linearised refit); the scale
   factor and any parameter on a bound are printed.
   **F is then the largest share over objects, using the refit bend where it was computed and
   the no-refit bend elsewhere.** The word thresholds are unchanged. The no-refit F is printed
   beside it. The error draws stay on the no-refit statistic (generous); if a draw-based share
   reaches 0.10 the word is provisional as the criteria say.
3. **K6 names the cluster with the largest bend**, not the object: the control checks that
   small kicks respond linearly, and the largest object is a satellite whose effect is not
   small. The LMC's own ratio is printed as information. K6's outcome in the first run was not
   read before this change and is void in any case.
4. Mutation M1 compares the no-refit nominal F of the two runs (mutation runs skip the refit,
   the error draws and K4 to K6).

## D2 (2026-12-20, committed alone, before the corrected run)

While setting the first run's outputs aside, its last control lines were printed. K4 and K6
are void (they used the form B field). **K5 is a halo-field control and its outcome is valid:
it failed.** The ten largest halo-field bends computed with the tabulated field differ from
the analytic field by up to 0.035 degrees, against a tolerance of 10 percent or 0.002 degrees.

The tolerance is not changed. The cause addressed is numerical: the tabulated fields were read
by bilinear interpolation on the 0.05 kpc grid, which is coarse where the field changes fast
(the bulge, where several of the ten objects orbit). The tables are now read with a cubic
spline (same grid, same values), for the tabulated halo field of K5 and for FB-A alike. K5 is
then judged again as frozen. If it still fails, the lane reads NOT EVALUABLE as frozen and the
size of the tabulation error is reported against the word thresholds as information.

One thing K5 never covered is stated here: FB-A's table is filled from the PSR1 solver's own
grid, which is coarser than 0.05 kpc. An information line (K5b, not a control) passes the halo
field through that same grid and prints how much the ten largest bends move, so the reader has
the size of that error for form B.
