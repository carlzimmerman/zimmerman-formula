# SYL2 frozen criteria: can a catalogued cluster or dwarf make the Sylgr bend in form B's field?

Committed alone, before any script, run or number of this lane. Information only: no gate word
moves. kappa = 1/2 is fitted; the two footings are never pooled. Follows SYL1 (same folder
level), whose open point was that form B has no dark clumps, so a real bend needs a seen cause.

## Question

SYL1 found the bend of the Sylgr stream (Tail minus Wall, about -2.8 degrees) in every reading
of form B's field. The source (D. J. Alba, Zenodo 10.5281/zenodo.25418494) swept 165 globular
clusters and 24 satellites through its dark-halo field over the last 1 Gyr and found none close
enough; it then showed that a dark clump (3e7 Msun at 0.5 kpc, 880 Myr ago) makes -0.68 degrees.
This lane repeats the sweep in form B's field, where orbits differ and a perturber's pull is
stronger than Newton's, and measures the bend each catalogued object actually makes.

## Data (already on disk, no new download)

The source's archive, verified in SYL1 (K0): `inputs/baumgardt_exact_165_gcs_6d.csv` (165
clusters: position, distance, proper motion, radial velocity, mass, errors),
`inputs/mw_satellites_6d.csv` (24 satellites, no errors), `results/sylgr_perturbers_1gyr_exact.csv`
(the source's own sweep, 189 rows), `results/master_metrics.json` (its flyby numbers). The
source's code is read as text and never executed. Machinery re-used from SYL1's committed
`syl1.py` (frame, coordinate maps, fields, track) and SYL1's fitted orbits in `syl1.json`.

## Fields

- **H0**: the source's fiducial halo field (reproduction and comparison).
- **FB-A, canonical and alt**: McMillan baryons, the six-rule law solved as a field equation
  (PSR1 solver), zero external field. This is the reading of form B that is a field equation,
  so it is the one in which a perturbation is defined. Beyond the tabulated box (R 45, |z| 35
  kpc) the field is continued by the law applied to the total baryonic mass as a point; the
  mismatch at the box edge is printed. Stream nodes must never leave the box.

## Method

1. **Nodes.** 63 stream nodes at phi1 = -7 to 24 in 0.5 degree steps on each field's own fitted
   orbit (SYL1), built as the source builds them.
2. **Sweep.** Nodes and all 189 objects are integrated back 1 Gyr (4000 steps of 0.25 Myr) in
   the smooth field. Per object: closest approach to any node, its time, relative speed, and
   the source's impulse figures (2GM/(b v), and its differential form).
3. **Direct response (the graded statistic).** The nodes are integrated forward again from
   1 Gyr ago to today while one object, moving on its own orbit, pulls on them as a Plummer
   sphere (scale 0.005 kpc for clusters, 1 kpc for satellites). The pull enters as the tide in
   the Galactocentric frame: pull at the node minus pull at the origin. The object's bend is the
   Tail-minus-Wall median of the nodes' present-day phi2 displacement, read at the 105 members'
   phi1 (no refit; a smooth displacement that a refit would absorb is therefore counted, which
   is generous to finding a perturber).
4. **Form B's pull.** Two brackets in FB-A: Newtonian pull (lower), and the pull multiplied by
   1 + a0/|g| at the node, g being form B's field there (upper: this is 1/mu, the largest
   factor the linearised law gives in any direction). The word uses the upper bracket.
   Satellite masses in the table include dark matter, so in form B their lines are upper
   bounds twice over.
5. **Errors.** For the ten clusters with the largest nominal bend in each field: 100 draws of
   distance, proper motion, radial velocity and mass from the catalogue errors with the
   source's floors, seed 20261220; the 95th percentile of |bend| is used.
6. **Flyby calibration.** The source's flyby is mirrored in H0 (control K2) and then run
   unchanged in FB-A (information: what the same dark clump would do in form B's field).

## Word, per footing

obs = |bend| of FB-A on that footing from SYL1. For each object f = |bend_model| / obs at
nominal, and for the ten error-sampled clusters also the 95th percentile. F = the largest f.

- **SYL2-NO-KNOWN-PERTURBER** if F < 0.10.
- **SYL2-MINOR-CONTRIBUTOR** if 0.10 <= F < 0.50.
- **SYL2-CANDIDATE-PERTURBER** if F >= 0.50.

A word other than the first is provisional: it must be confirmed by running the recipe's own
refit on the perturbed sample, added by a departure note before the word is claimed. The same
F is printed for the Newtonian bracket and for H0, with no word.

## Controls (all must pass, else NOT EVALUABLE)

- **K1 sweep reproduction (H0).** For the ten clusters closest to the stream in the source's
  table: closest approach within 0.05 kpc and impulse 2GM/(b v) within 5 percent of the
  source's values; Sagittarius's closest approach within 0.5 kpc.
- **K2 flyby reproduction (H0).** The source's no-kick and kicked flyby bends (-0.0482 and
  -0.6809 degrees) within 0.02 degrees each.
- **K3 reversibility.** Unperturbed nodes integrated back and forward return to their start
  within 1e-6 kpc; no node evaluation outside the FB-A table box.
- **K4 step.** Halving the step changes each of the ten largest nominal bends by less than
  5 percent or 0.002 degrees.
- **K5 table.** In H0, the ten largest nominal bends computed with the field tabulated like
  FB-A agree with the analytic field within 10 percent or 0.002 degrees.
- **K6 linearity.** Doubling the mass of the object with the largest bend doubles its bend
  within 2 percent.
- **K7 kick.** In zero field, a Plummer mass passing a particle at rest in a straight line
  gives the particle 2GM b/((b^2 + a^2) v) within 1 percent.

## Mutations (separate outputs)

- **M1** all masses times 10,000: F must be at least 100 times the graded F on each footing.
- **M2** the flyby kick reversed in sign: K2 must fail.
- **M3** G times ten in the perturber's pull: K7 must fail.

## Outputs

`syl2.py`, `syl2.out`, `syl2.json`, `syl2_MUTATE_M<k>.out`, a Lean arithmetic certificate with
a failing twin, `SYL2_RESULT.md`.

## Not tested here (to be stated in the result)

The disc, the bar and gas clouds; objects not in the two tables; the stream not following one
orbit; perturbers older than 1 Gyr; a time-dependent Milky Way. Satellite errors are not
sampled (the table has none). The readings FB-v, FB-phi, FB-PD are not field equations and are
not used.

## Prior expectation, recorded

The source's halo sweep found no object within 1.6 kpc and cluster impulses below 0.03 km/s,
against several km/s for its dark clump. Form B's stronger pull is a factor of about 1.5 to
2.5. The expected word is SYL2-NO-KNOWN-PERTURBER.
