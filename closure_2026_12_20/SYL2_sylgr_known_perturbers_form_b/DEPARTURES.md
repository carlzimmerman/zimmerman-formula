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

## D3 (2026-12-20, committed alone, before the corrected run; no valid form B number exists yet)

The first run's halo-field table (valid, kept in `syl2_run1_void.out`) shows two things about
the frozen method itself. Both are fixed here by rules that do not look at any form B number.

1. **The Galaxy's recoil.** The criteria take the tide as the pull at the node minus the pull
   at the origin *point*. For an object that passes close to that point (bulge clusters) the
   second term is a kick of the "origin" at every pericentre, and the kicks pile up: clusters
   whose closest approach to the stream is 7 to 8 kpc and whose impulse figure is 0.002 km/s
   came out with bends of 0.01 to 0.04 degrees. That is an artefact (the Galaxy's centre is
   not a free particle; a cluster inside the bulge moves the Galaxy's centre of mass by a
   fraction of a parsec), and it makes the table control K5 hypersensitive to those orbits.
   **Graded form from here on:** the recoil term is the acceleration of the centre of mass of
   a Plummer sphere of scale 3.0 kpc (the scale length of the recipe's disc, not chosen here)
   under the perturber's pull, G M X / (|X|^2 + 3.0^2)^1.5. For a distant body (the Magellanic
   Clouds at 50 kpc) this changes the term by under one percent. The frozen point form is
   still run in the halo field and its F printed as information.
2. **Where the displacement is read.** The first script read each node's displacement at the
   node's label (its phi1 before the perturbation). For a massive distant body the nodes also
   move along the stream, so the displacement is now read at each node's present-day phi1
   (the perturbed stream as it would be seen), for phi2 and for the three velocity
   observables the refit needs. The largest along-stream shift of a node is printed per object.
3. **Table grid.** The tables used by the sweeps start at R = 0 (mirrored across the axis and
   the plane), so no object is handled by clamping inside 0.2 kpc. The fitted track and the
   refit keep SYL1's own table and reader, so the fitted orbits are those of SYL1.

Controls, tolerances, word thresholds and mutations are unchanged.

## D4 (2026-12-20, committed alone, before the run it governs)

**What the second run showed** (script c6aeab8738, outputs kept as `syl2_run2_d1rule.out` /
`.json`; all seven controls pass). The clusters are settled and need nothing below: no
cluster reaches 1 percent of the observed bend in any field, with or without the refit, and
the largest 95th percentile of the error draws is 3.8 percent (NGC 6715, alt footing).

The three massive satellites are not settled, because **D1's linearised refit is not valid
for them**. Their pull moves the nodes 8 to 35 degrees *along* the stream in form B's field
(the Magellanic Clouds, Sagittarius), the response is far from linear in the mass (doubling
the LMC's mass gives 0.0000 times its no-refit bend, control K6's information line), and the
nodes run off the end of the tabulated track. Scaling such a displacement down and the answer
back up is then meaningless. By D1's rule as written the run printed, on the canonical footing,
F = 1.96 from the LMC (a "refit bend" of +5.6 degrees from a scale factor 0.018) and
SYL2-CANDIDATE-PERTURBER, and on the alt footing F = 0.013 and SYL2-NO-KNOWN-PERTURBER, where
the LMC was never refitted because its no-refit bend happened to be -0.007 degrees. Neither is
a result; both are recorded here as what the D1 rule gave.

**Rule from here on, fixed before it is run.** An object is *outside the linear regime* in a
field if, in either bracket, a node moves more than 1 degree along the stream or a member's
phi2 displacement exceeds 0.5 degrees. For such an object, in every bracket of that field, the
D1 number is replaced by the **non-linear refit**:

- for orbit parameters p, nodes are placed on the smooth-field orbit of p (every 1.5 Myr over
  plus and minus 150 Myr), taken back 1 Gyr in the smooth field, and brought forward to today
  with the object's pull (same tide, recoil and bracket as the direct response); the present-day
  nodes are the perturbed stream of p;
- p is fitted so that this perturbed stream matches the noise-free unperturbed sample at the
  105 members' phi1 (the recipe's four observables, scales and loss; start at the field's
  fitted orbit; bounds that orbit plus and minus 5 degrees, 2 kpc, 8 and 8 mas/yr, 80 km/s);
- the object's bend is the Tail-minus-Wall median of (perturbed stream minus sample) in phi2
  at the best fit, minus the same quantity for a zero-mass object. The final cost, any
  parameter on a bound and whether the nodes cover the members are printed.

In words: a stream that was an orbit before the object arrived is evolved under the object,
and the observer is allowed any orbit to explain it; what no orbit absorbs is the bend.
F and the word thresholds are unchanged; F uses this number for objects outside the linear
regime, D1's linearised refit for the other objects D1 selects, and the no-refit bend elsewhere.

**Added control K8** (must pass like the others): the zero-mass refit returns a bend below
0.002 degrees in every field; and for the cluster with the largest no-refit bend that is inside
the linear regime, in each field's word bracket, the non-linear and the linearised refit agree
within 0.002 degrees.

**Information line, no word:** the same non-linear refit for the LMC at 3e9 solar masses (the
order of its stars and gas; form B gives it no dark halo), upper bracket.

## D5 (2026-12-20, committed alone, before the run it governs)

**What the third run showed** (script 60b9b01240; stopped by hand after the canonical block,
what it had printed is kept as `syl2_run3_stopped.out`; it wrote no result file). The
non-linear refit of D4 was built wrongly in two ways, and its own control caught it:

- **K8 failed.** The zero-mass refit returned +0.0051 degrees against the 0.002 limit. Cause:
  the stream covers only about 6 Myr of its orbit (it moves 350 km/s across the sky at 3.6
  kpc), so nodes every 1.5 Myr are 8 degrees apart and a straight line between them is not
  the stream.
- **The LMC fits did not converge** (cost left 3,700 to 12,000, parameters on a bound, nodes
  not covering the members). Cause: D4 anchored the stream on its orbit *before* the object
  arrived, so with the LMC the whole stream lands a kiloparsec away today and the fit has to
  walk the orbit back across the bounds.

No number of that run is used. **Changes, fixed now:**

1. **Nodes every 0.05 Myr over plus and minus 8 Myr** (about 0.3 degrees apart).
2. **The stream is anchored where it is seen today.** For orbit parameters p, the reference
   point (the recipe's point at ra = 178.313 with p) is taken back 1 Gyr *with* the object's
   pull; the stream then is the smooth-field orbit through where the reference point was;
   all its nodes are brought forward to today with the pull. The stream today passes through
   the reference point by construction, so the fit starts close and only has to absorb what
   the object did differently along the stream. The family of streams is the same as in D4
   (any smooth-field orbit 1 Gyr ago); only its labelling changed.

Everything else of D4 stands: the fit, its bounds and loss, the bend as what no orbit absorbs,
the zero-mass subtraction, which objects get it, control K8 with its limits, the word rule.

## D6 (2026-12-20, committed alone, before the run it governs)

**What the fourth run showed** (script a0c050cb69, outputs kept as `syl2_run4_k8fail.out` /
`.json`). Control K8 failed again and the run reads NOT EVALUABLE: the zero-mass refit left a
cost of 116 and the flag "nodes do not cover the members" was printed for most refits. Cause:
D5's node span (plus and minus 8 Myr about the reference point) is wrong for this stream. On
the fitted orbit the members' range phi1 = -7 to 24 runs from 3 Myr *ahead* of the reference
point to 25 Myr *behind* it, at 2.7 to 11 kpc from the Sun: the stream is seen nearly end-on.
No non-linear refit number of that run is used. (Its clusters, linearised refits, error draws
and controls K1 to K7 repeat the second run and stand.)

**Change, fixed now:** the nodes cover 6 Myr ahead to 40 Myr behind the reference point, every
0.05 Myr within 6 Myr of it and every 0.4 Myr beyond (the sky moves slowly there). Nothing
else changes.

**Information lines added, no word:** the LMC at half its catalogue mass in each field's word
bracket (does the refit bend scale with the mass), and the sign of every refit bend is printed
beside the observed bend's sign, because the frozen share F uses the size only.
