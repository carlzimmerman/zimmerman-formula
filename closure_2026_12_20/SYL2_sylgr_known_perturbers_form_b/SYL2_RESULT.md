# SYL2 result: can a catalogued cluster or dwarf make the Sylgr bend in form B's field?

Date 2026-12-20. Information only; kappa = 1/2 is FITTED; the two footings are never pooled.
Source of the stream analysis: D. J. Alba, Zenodo 10.5281/zenodo.25418494 (its code is read
as text, never executed; its cluster and satellite tables are used as they are). Builds on
SYL1 (same folder level): fitted orbits, frame and fields are SYL1's.

## Verdict in plain words

**No catalogued globular cluster or dwarf galaxy makes the Sylgr bend, in the halo field or in
form B's field.** The only object that matters is the Large Magellanic Cloud, and it bends the
stream the **other way**.

**Frozen word: SYL2-CANDIDATE-PERTURBER on both footings, and it overstates.** The frozen
share F compares sizes only, without the sign. It is of order one for a single object, the
LMC, taken at the catalogue's dark-halo mass (1.5e11 solar masses) with form B's factor on
top, a mass form B does not give it; and the LMC's bend is positive while the observed bend is
negative. Read with the sign, no catalogued object produces a bend of the observed sign larger
than 3.7 percent of it. The word is reported as frozen; the reading above is what the numbers
support. For form B this is the unfavourable reading: SYL1's open risk (form B has no dark
clumps, so a real bend needs a seen cause) stands, because no seen cause was found.

## Numbers (fifth run, script d9768e152b, `syl2.out`, `syl2.json`)

Observed bend (Tail minus Wall): -2.782 (halo field H0), -2.873 (form B FB-A canonical),
-2.848 (FB-A alt) degrees. "Bend" below is what is left after the observer refits an orbit.
"Upper bracket" multiplies the object's pull by form B's factor 1 + a0/|g| at the stream.

| object | H0 | FB-A canonical, Newtonian pull / upper bracket | FB-A alt, Newtonian pull / upper bracket |
|---|---|---|---|
| LMC, 1.5e11 (dark-halo mass) | +0.568 (20.4 %) | +0.648 / +2.984 (104 %) | +0.547 / +2.816 (98.9 %) |
| LMC at half that mass | +0.284 | +1.423 (upper) | +1.179 (upper) |
| LMC at 3e9 (stars and gas) | n/a | +0.058 (2.0 %, upper) | +0.049 (1.7 %, upper) |
| SMC, 1e10 | +0.012 | +0.018 / +0.074 (2.6 %) | +0.006 / +0.025 |
| Sagittarius, 5e8 | +0.017 | +0.021 / +0.078 (2.7 %) | -0.105 (3.7 %) / +0.280 (9.8 %) |
| largest cluster, after refit | 0.016 % | 0.07 % | 0.73 % (NGC 6715) |
| clusters, 95th pct. of error draws (no refit) | 0.07 % | 0.45 % | 3.8 % (NGC 6715) |
| largest other dwarf (no refit) | 0.06 % | 0.24 % | 0.29 % |
| F (frozen, size only) | 0.204, no word | 1.039 | 0.989 |

- **Clusters.** 165 clusters, none matters. Closest approach in 1 Gyr: NGC 5634 at 1.66 kpc
  (H0), NGC 5904 at 2.08 kpc (canonical), NGC 362 at 0.89 kpc (alt). Largest bend without
  refit 0.002 (H0) to 0.008 degrees (form B, upper bracket), from omega Centauri.
- **The LMC.** Its bend scales with its mass (half the mass gives half the bend within 10
  percent), so the answer for form B depends on what the LMC weighs there: 2 percent of the
  bend at a baryonic mass, about 100 percent at the dark-halo mass with form B's factor. Form
  B's own pull of the LMC (no halo, its own law in the Milky Way's field) was not computed
  here. In every case the sign is opposite to the observed bend.
- **For the halo picture** the same holds: the LMC at 1.5e11 moves the bend by +0.57 degrees,
  a fifth of its size, the wrong way. Taken at face value the bend net of the LMC is larger,
  not smaller. The LMC is a point-like sphere here (1 kpc), so this is an upper bound on what
  an extended LMC halo would do.
- **Geometry found on the way.** On the fitted orbit the members' range runs from 2.7 to 11
  kpc from the Sun: the stream is seen nearly end-on, which is why a distant heavy body acts
  differently on its two ends.
- **The source's dark clump** (3e7 solar masses, 0.5 kpc, 880 Myr ago): reproduced in H0
  (-0.681); the same clump in form B's field gives +0.517 (canonical) and -0.351 (alt), so that
  flyby's outcome is fragile to the field. Information only; form B has no such clump.

## Controls and mutations

All eight controls pass: K1 the source's sweep reproduced for the ten closest clusters
(differences 0.0000 kpc and 0.000 percent); K2 the source's flyby reproduced (-0.0482 and
-0.6809); K3 nodes return to 1e-12 kpc and never leave the table; K4 step halving changes a
top-ten bend by 8e-5 degrees; K5 tabulated against analytic halo field 9e-8 degrees (K5b,
through the solver's own grid: under 1 percent); K6 doubling omega Centauri's mass gives
1.9967 times its bend; K7 straight-line kick to 1e-5; K8 the non-linear refit returns
-0.0001 to -0.0002 degrees for zero mass and agrees with the linearised refit for a cluster.

Mutations: M2 (flyby kick reversed) bites, K2 fails (-0.735); M3 (G times ten in the pull)
bites, K7 fails (ratio 10.0). **M1 did not bite as registered**: with all masses times 10,000
the no-refit F rose 11.6 and 6.1 times, not 100, because the graded value is already of order
one from the Magellanic Clouds and cannot rise a hundredfold; the clusters alone rose 3,514
and 1,033 times (print-only information line added after the graded run).

Lean certificate `SYL2.lean`: 45 statements, exit 0; the twin negating each fails on all 45.
It certifies the arithmetic and the word rule only.

## Departures (six, each committed alone before the run it governs; see DEPARTURES.md)

The lane took five runs. D1: the first run's form B half was void (a unit slip of this lane's
script); refit confirmation brought forward. D2: the table control failed; tables read with a
cubic spline, tolerance unchanged. D3: the Galaxy's recoil taken on an extended body, because
the frozen origin-point form piles up kicks from bulge clusters (0.04 degrees of artefact);
displacements read where the nodes are today. D4 to D6: the linearised refit is not valid for
the massive satellites (they move the stream 8 to 35 degrees along itself), so a non-linear
refit was built, failed its own control twice (node spacing, then node span) and was fixed
before the run that counts. **The satellite numbers therefore come from a method fixed after
earlier runs were seen; the cluster numbers do not depend on it.** Every earlier run's output
is kept (`syl2_run1_void`, `syl2_run2_d1rule`, `syl2_run3_stopped`, `syl2_run4_k8fail`).
The second run printed opposite words on the two footings by the D1 rule; both were artefacts.

## Not tested

Form B's own pull of the LMC; an extended LMC halo; the Milky Way's response to the LMC beyond
a rigid recoil; dynamical friction; errors on the satellites' orbits; the disc's spiral arms,
the bar and gas clouds; objects not in the two tables; perturbers older than 1 Gyr; a stream
that is not one orbit; SYL1's other readings of form B's field (FB-v, FB-phi, FB-PD). The
membership caveats of SYL1 stand: 13 Tail stars, a candidate finding of one source.

## What may be said

No catalogued cluster or dwarf makes the bend in either field. The LMC is the one known body
large enough to matter and it pushes the other way. Do not say form B explains the bend, that
a perturber was found, or that the halo picture fails; do not quote the word
SYL2-CANDIDATE-PERTURBER without its sign caveat.
