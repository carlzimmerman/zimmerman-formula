# SYL1 — FROZEN CRITERIA

**The Sylgr stream bend, with form B's own Milky Way field as an eighth model.**
Frozen 2026-12-20, committed alone, before any script of this lane exists, before the
data archive is on this machine, and before any form B number for this stream exists.

## 0. What is tested and what is not

Source result (public): Jimenez Alba, D. (2026), "Gaia DR4 + DESI Sylgr 6D stream bend",
Zenodo 10.5281/zenodo.25418494 (release v1.0.0, CC-BY-4.0; repository
`gaia-dr4-desi-sylgr-6d-stream-bend` of the GitHub user `Belzedar94`). It reports, for 105
candidate members of the Sylgr stream (Gaia DR4 astrometry, DESI DR1 radial velocities), a
candidate bend of **-2.78 deg** between two groups of stars, measured relative to one smooth
orbit fitted in a bulge + disc + NFW-halo field, and the same within -2.52 to -2.90 deg in
seven variants of that field (halo flattening 0.70 / 1.40, halo mass x0.60 / x1.60, static and
moving LMC). Every one of the seven has a dark halo. A simple dark-subhalo flyby gave -0.68 deg.
The author grades the result as a candidate and lists the Galactic bar, an unmapped branch,
incomplete DESI coverage and membership selection as open.

This lane asks what the frozen law (form B, six rules; kappa = 1/2, the share 5.41 and L* are
FITTED) gives for the same stars with the same recipe when the halo models are replaced by the
law's own Milky Way field. **It is information for the gate card. No gate word moves. It is
not a registered gate row.** The lane never says the data favour the framework, and never says
LCDM fails: the halo models tried in the source are seven smooth fields, not LCDM's full
content (subhaloes, bar, LMC wake).

Prior expectation, recorded before the run: the bend is measured relative to the best smooth
orbit, so a smooth field of any kind is expected to leave most of it.

## 1. Data

- Archive `gaia-dr4-desi-sylgr-6d-stream-bend-v1.0.0.tar.gz`, 10,668,588 bytes, from the Zenodo
  record above. Kept outside version control under `_external_data/`; none of its files is
  committed here. A `MANIFEST.txt` beside it records size, sha256 and the md5 Zenodo publishes.
- Used from it: the 105-star ledger (`results/sylgr_105_id_ledger.csv`), the DR4 astrometry of
  the members, the stream track file that defines the frame, the 26,281-star DESI strip (Q5
  only), and the per-model table (`results/sylgr_potential_stress_tests.csv`) as the target of
  control K1.
- The source's code is **read as text, never executed**. Every number of this lane comes from
  this lane's own script. Gaia source identifiers are read as exact integers.

## 2. The recipe (the source's, re-implemented)

Frame: great circle through the source's track file (pole = third singular vector, phi1 = 0 at
the track's middle point). Groups by phi1: Body < 7.5, Wall [7.5, 10), Tail [10, 24]; expected
71 / 21 / 13. Orbit: one test-particle orbit through ra = 178.313 deg, free parameters dec,
distance, pmra, pmdec, RV; integrated +-60 Myr; fitted to all 105 stars by least squares with
the soft-L1 loss on phi2, mu1, mu2 and RV with scales 1 deg, 0.40 mas/yr, 0.30 mas/yr, 5 km/s;
the source's starting point, bounds, step and solar parameters. For each star dp2 = phi2 minus
the fitted track's phi2 at its phi1.

**bend = median(dp2, Tail) - median(dp2, Wall).**

## 3. Fields (lines)

Halo lines (reproduction): H0 fiducial, Hq07, Hq14, Hm06, Hm16, exactly as in the source's text.
The two LMC lines are not rebuilt (they equal the fiducial to two decimals in the source).

Form B lines, each on **each footing** (canonical a0 = 9.360324825027975e-11, alt
1.1312035414413022e-10 m/s^2; never pooled), baryons = McMillan (2017) as already coded in the
record, external field zero inside 300 kpc (Carl's decision of 2026-11-12, actual-field reading):

- **FB-A** the six-rule law solved as an axisymmetric field equation (the PSR1 solver,
  `closure_2026_12_07/PSR1_pulsar_line_of_sight_accelerations/psr1_field.py`, mu(x) = x/(1+x)),
  re-run only to write a larger output box; nothing else changed.
- **FB-v, FB-phi, FB-PD** the three sealed DR4 readings of the off-plane field
  (`campaign_fresh_gravity/CFG553_sealed_gaia_dr4_predictions/cfg553_predict.py`: RM-v, RM-phi, PD).

The record does not fix the law's field off the plane (decision of 2026-11-24, DR4 Milky Way
seal: the bracket of readings stands). So **a word is claimed on a footing only if all four
readings give it**; otherwise the footing reads SPLIT BY READING and each reading is listed.

Information lines: **N0** the same baryons with Newton and no halo; **FB-A-w** FB-A with the
fit bounds widened by 1.5x about their centre (also run for any line whose best fit sits on a
bound).

## 4. Questions and word rules

Uncertainties: bootstrap over stars within each group, B = 300, orbit refitted each time, the
same resamples for every line (paired), seed 20261220.

**Q1 BEND (word-bearing).** For each form B line, d = bend(line) - bend(H0), with paired
bootstrap sigma_d, and sigma_b the bootstrap sigma of bend(line).
- BEND REMOVED: |bend| < 2 sigma_b.
- BEND REMAINS: |bend| >= 2 sigma_b and |d| <= 2 sigma_d.
- BEND CHANGED (SMALLER / LARGER): |bend| >= 2 sigma_b and |d| > 2 sigma_d.

**Q2 TRACK (word-bearing, like for like).** C = the source's own soft-L1 cost at each line's
best fit (105 stars, four observables, the source's scales). D = C(line) - C(H0) with paired
bootstrap sigma_D.
- FORM B FITS THE TRACK AS WELL: |D| <= 2 sigma_D.
- HALO FIELD CLOSER: D > 2 sigma_D.  FORM B CLOSER: D < -2 sigma_D.
- FRAGILE if the word differs against any of Hq07, Hq14, Hm06, Hm16.
Per-group (Body / Wall / Tail) and per-observable residual medians are printed for every line,
so that a level word cannot hide a shape difference.

**Lane word per footing:** `SYL1-<Q1 word>/<Q2 word>`, or `SYL1-SPLIT-BY-READING`.

**Q3 parallax (information).** Mean and chi-square of (DR4 parallax - 1/d_orbit) over the 105
stars per line; no zero-point correction; no word.

**Q4 (information).** N0 against H0 and against FB-A: bend and D.

**Q5 membership (information; a check of an assumption in the source).** The members were
selected around a seed orbit computed in a halo field. Re-select from the 26,281-star strip
with the source's cuts around FB-A's own best-fit orbit (one pass), per footing: how many of
the 105 survive, how many enter, and the bend of the re-selected sample.

## 5. Controls (every one must pass, else NOT EVALUABLE)

- **K0 data:** archive size 10,668,588 bytes and md5 equal to Zenodo's; ledger has 105 rows.
- **K1 reproduction:** this lane's re-implementation gives bend within 0.05 deg of the source's
  table for H0, Hq07, Hq14, Hm06, Hm16 (-2.78, -2.90, -2.73, -2.90, -2.52) and anchor distance
  within 0.02 kpc (3.630, 3.687, 3.605, 3.612, 3.652).
- **K2 groups:** 71 / 21 / 13.
- **K3 field:** circular speed at the Sun reproduces the record: FB-v 226.4 / 231.7 km/s and
  FB-A 215.3 / 220.5 km/s (canonical / alt), each within 0.5 km/s.
- **K4 integrator:** halving the step changes every bend by less than 0.01 deg; integrating
  forward then back returns to the start within 1e-6 kpc.
- **K5 null and injection:** 200 mock samples on H0's fitted orbit at the real stars' phi1,
  with each group's observed robust scatter and no bend: mean recovered bend within 2 standard
  errors of zero. The same with -2.78 deg added to the Tail: recovered within 2 standard errors
  of -2.78. The null spread is printed beside the bootstrap sigma.
- **K6 table:** the rebuilt FB-A table equals the stored PSR1 table on their common box within
  1e-3 relative.

## 6. Mutations (each must bite; separate output files)

- **M1** Wall and Tail labels swapped: bend(H0) > +2.0 deg.
- **M2** halo mass set to zero inside the line labelled H0: K1 fails.
- **M3** a0 x 10 in the form B lines: K3 fails by more than 5 km/s.
- **M4** stream pole reversed: K2 fails.

## 7. Certificate, departures, outputs

Lean certificate of the printed table and of every inequality a word uses, generated from the
result file; a twin with one altered number must fail. Any departure is written to
`DEPARTURES.md` and committed alone before the number it affects. Script committed before its
first run. Outputs `syl1.out`, `syl1.json`, `syl1_MUTATE_M<k>.out`; result `SYL1_RESULT.md`.
Single process, niced; if the bootstrap would run past three hours, B is reduced by a departure
committed before the graded run.

## 8. Limits stated in advance

Thirteen Tail stars; the source's own grade is "candidate". The sample, its membership cuts and
its radial velocities are the source's. A single test-particle orbit is not a stream model.
The law's off-plane field is open in the record, hence the bracket. Whatever the word, the
framework has no dark subhaloes to call on for a local kick: if the bend is real and remains,
it has to come from baryons (bar, gas, a cluster or dwarf passage), from the stream's own
history, or from the sample.
