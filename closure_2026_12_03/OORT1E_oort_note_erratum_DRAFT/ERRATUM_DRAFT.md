# DRAFT erratum to "The Oort Cloud as an External-Field-Effect Instrument: a Conditional Joint Signature with Gaia DR4"

**DRAFT. Not filed, not in force.** Filing it as a new version of the Zenodo record is the owner's act and needs his
separate word. Drafted at the owner's request on 2026-12-03 ("Yes, draft it", in answer to "Do you want me to draft the
erratum for that record?").

- Record corrected: version v1 (2026-08-16), DOI 10.5281/zenodo.21966646 (concept DOI 10.5281/zenodo.21966645).
  Source in this repository: `opus_48_extended_research/papers/OORT_CLOUD_EFE_INSTRUMENT.md`.
- Basis of the correction: lane OORT1, `closure_2026_12_03/OORT1_oort_cloud_efe_test/` (criteria origin 4b98fba425,
  committed alone first; templates and forward route origin f9d0c6ecff; amendment A1 origin be95d905a4; amendments A2 and
  A3 and the third run on origin at f0d5da3ae6).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing. Nothing here says the
data confirm, support, rule out or close anything.

---

## The erratum text (what would be filed)

### Summary

Version 1 priced the Oort cloud as a test of the acceleration-scale law with the external field of the Galaxy present.
Its central numbers were a 7 % modulation of the comet energy spike and a 17 % modulation of the injection rate. Version 1
said those numbers rested on scaling exponents that were "stated not derived" and listed the derivation as owed. The
derivation has now been done. It does not give a 7-17 % modulation. Three statements of version 1 are withdrawn, one is
answered, and one input is updated. No detection was claimed in version 1 and none is claimed here.

### 1. Withdrawn: the 7 % and 17 % directional modulation (abstract, result 1; section 2)

Version 1 treated the response tensor (B_par = 1.4732, B_perp = 1.2598, canonical footing) as a direction-dependent
strength of gravity that rescales the Galactic tide's injection of comets: (B_par/B_perp)^(3/7) = 1.069 for the spike and
B_par/B_perp = 1.169 for the rate.

Derived from the same tensor, the anisotropic part of the Sun's own potential is a torque on each comet, and it is not
small:

- In the zone where the external field dominates, the linear-response point solution is
  phi = -K / (r sqrt(1 - delta cos^2 theta)), with theta measured from the external-field axis and
  delta = 1 - (B_perp/B_par)^2 = 0.2687 (canonical) / 0.2916 (alt).
- At 20,000-60,000 AU and theta = 45 degrees the tangential force is about 0.20-0.21 of the Sun's Newtonian pull.
  Averaged over an orbit it is about 30 times the torque of the Galactic vertical tide at a = 30,000 AU.
- One orbit changes a comet's angular momentum by an amount of the order of the angular momentum itself.

The consequence is the opposite of a small modulation. The loss cone is refilled every orbit from every direction, except
near the great circle perpendicular to the Galactic-centre axis. The Newtonian tide's known signature (aphelia of
dynamically new comets avoid the Galactic equator and the Galactic poles) is erased. With V the strength of that
signature on an unselected sky:

| case | canonical | alt |
|---|---|---|
| Newtonian tide | +0.103 | +0.103 |
| the law, unscreened | +0.006 | +0.005 |

The 7 % and 17 % figures are withdrawn. So is the sentence that constant-a0 MOND "predicts a fixed 17 %", which used the
same scaling.

### 2. Withdrawn: the near-cancellation of a uniform boost (abstract; section 2)

Version 1 said a uniform boost nearly cancels in comet injection and shifts the spike by about 6 % (G_eff^(1/7)). It does
not cancel. The deeper outer potential shifts the catalogue-frame ("original") 1/a of arriving comets by -9.6e-5 AU^-1
(canonical). In a forward integration of a 60,000-comet cloud, 46 % (canonical) / 59 % (alt) of new comets with catalogue
1/a < 1e-4 AU^-1 arrive on orbits that a Newtonian reduction would call hyperbolic; under Newton the fraction is 0 %.

### 3. Withdrawn as numbers: the 16.7 % and 12.1 % table and the "computable ratio" (abstract, result 3; section 5)

The table of rate anisotropy against the charge (16.7 % at the floor, 12.1 % at the ceiling) was built on the scaling of
item 1 and falls with it. The idea that a local a0 would move the comet statistics and the wide-binary boost together
has not been re-derived and is not tested by anything here. Two further points on section 5:

- The relativistic completion that section 5 refers to is no longer the record's adopted form. The adopted form
  ("form B") is screened at these distances and predicts the Newtonian comet pattern (its departure is 6e-9 of the
  unscreened one). The sentence "the kernel-level prediction of section 2 therefore is the framework's prediction" no
  longer holds.
- The silence bounds quoted for that earlier completion were not re-examined.

### 4. Answered: the owed power analysis (section 4; section 6, third bullet)

Version 1 called the comet catalogues a "free cross-check" with "hundreds of quality orbits" and left the statistical
power as an owed analysis. The analysis: separating the erased pattern from the Newtonian one at 3 sigma in half of mock
catalogues needs about 230 dynamically new comets after cuts (the 3 sigma rate is 0.10-0.18 at N = 100, 0.58-0.77 at
N = 300, 1.00 at N = 1,000). The Newtonian false-alarm rate is 0.00 at every N.

Three catalogues were then examined under criteria frozen first:

| catalogue | comets kept | chance of a 3 sigma reading | word |
|---|---|---|---|
| JPL Small-Body Database (no original orbits; a proxy sample) | 81 | 0.09 / 0.10 | NO POWER |
| J/MNRAS/472/4634 (original barycentric orbits, quality classes) | 87 | 0.12 / 0.12 | NO POWER |
| CODE catalogue, version 3.4.0 (original orbits; original 1/a known to 20e-6 per au or better) | 261 | 0.62 / 0.62 | UNDECIDED |

The first two cannot decide. The third has the power to, and reads UNDECIDED on both footings, for this reason. A
selection effect was found before it was run (Amendment A2 of the lane): if fewer comets are discovered near the Galactic
plane, V rises even for an erased pattern (from +0.006 to about +0.04 when 30 % are lost inside 15 degrees of the plane).
A control was therefore fixed in advance: the dynamically old comets of the same catalogue, which should carry little of
the tide's pattern.

- New comets (261): V = +0.061 +- 0.016. The Newtonian value (also form B's) is +0.104, 2.6 sigma above the measurement.
  The floor allowed for contamination by old comets is +0.062. The unscreened law's value is +0.005 (canonical) / +0.004
  (alt), 3.5 / 3.6 sigma below the measurement.
- Control (51 old comets): V = +0.073 +- 0.034, as high as the new comets.

Two readings of the control stand at equal strength. Either discovery selection raises V for the whole catalogue, or old
comets keep a tidal pattern of their own and the control overstates the bias. The data cannot tell which, so the
selection-free value lies between -0.079 and +0.062, an interval that contains the unscreened value. On the comets not
used in the second catalogue (180) the test has no power. The three samples overlap and are not independent.

A fourth run then measured the discovery selection directly, under criteria frozen first (lane OORT4). Of the catalogue's
369 comets, 65 were first observed within 15 degrees of the Galactic plane, against 106 expected from their own orbits:
a deficit of 39 +- 7 %, 5.3 sigma from none. So comets near the plane are under-discovered, and by a large amount. In
the lane's model a deficit of that size raises V by at most about 0.026. Taking that off, V = +0.035 +- 0.016, which is
1.9 sigma above the unscreened value and 1.7 sigma below the Newtonian floor. That step rests on a model (parabolic
positions, a step-shaped selection, selection acting only on the sky position at first observation, which may be a
precovery) and is information only. The comet test does not decide between the Newtonian pattern and the erased one.

### 5. Updated input: the quoted measured kappa (section 6, last bullet)

Version 1 quoted "measured 0.551 +- 0.043" for kappa. The record later corrected that value: it mixed H0 conventions and
held the bulge mass-to-light ratio fixed, and the H0-consistent value is 0.58 +- 0.18 (`STANDING.md`, correction of
2026-10-19; `RETRACTIONS.md`). kappa = 1/2 remains fitted, not derived, as version 1 said.

### What stands from version 1

- Section 1, the geography: the transition radius of a solar-mass star (7,960 AU canonical, 7,250 AU alt), the zone
  where the external field dominates, and the response tensor itself. OORT1 reproduced the tensor (B_par 1.47322,
  B_perp 1.25984 canonical; 1.58535, 1.33433 alt).
- Section 3: the pricing of KIC 8462852 as a gravity instrument. It was not re-examined and nothing here touches it.
- Section 6, first bullet: no detection is claimed and nothing is frozen by the note.
- The prior-art flag on Milgromian Oort-cloud dynamics (marked literature-unverified in version 1) is still open.

### Limits of this erratum

- The corrected patterns rest on a model: Galactic tide constants (Oort A 15.3, B -11.9 km/s/kpc, midplane density
  0.10 Msun/pc^3, provisional), a reservoir N(a) ~ a^-1.5 over 3,000-100,000 AU, no passing stars, and a transition zone
  joined near 7,500 AU. Three variants of the transition agree on the erasure, and a second, forward-integration route
  gives the same result.
- The comet test does not decide: NO POWER on both footings in the first two catalogues, UNDECIDED in the third.
- The registered Gaia DR4 wide-binary labels are unchanged (UNDECIDED on both footings).

---

## Proposed one-line description for a version 2 of the record

Version 2 adds an erratum: the 7 % and 17 % modulations of version 1 do not survive a proper derivation (the unscreened
law would erase the Galactic-latitude pattern of new comets rather than modulate it); the record's adopted form is
screened and predicts the Newtonian pattern; three comet catalogues were examined; two lack the power to decide and the third reads UNDECIDED.

## Before this could be filed (not done here)

1. The owner's word to file it, recorded as a dated decision file committed alone.
2. A deposit kit: a build that copies every number above from the lane's files, an audit with planted-error twins, and
   a Lean certificate for the arithmetic (the two ratios of item 1, delta on both footings, the sigma distances of
   item 4).
3. A choice the owner may want to make: file this as a new version of the August record, or as a short standalone note
   that the August record's description links to.

## Where each number comes from

| number | file |
|---|---|
| tensor, delta, torque size, 30 x the tide, -9.6e-5 AU^-1 | `closure_2026_12_03/OORT1_oort_cloud_efe_test/FROZEN_CRITERIA.md`, section 1 |
| V on an unselected sky (Newton, unscreened), power against N, 46 % / 59 % | the same folder, `RESULT.md` (predictions, power forecast, caveats) |
| 81 comets, 0.09 / 0.10 | `RESULT.md`, "The test (step F)" |
| 87 comets, 0.12 / 0.12 | `RESULT.md`, addendum; `oort1_data_orig_result.json` |
| 261 comets, 0.62 / 0.62, V = +0.0615 +- 0.0160, Newton +0.1036, floor +0.0622, unscreened +0.0048 / +0.0039, control 51 comets V = +0.0726 +- 0.0340, interval [-0.079, +0.062], 180 comets | `RESULT.md`, addendum for Amendments A2 and A3; `oort1_data_code_result.json` |
| 6e-9 (form B against the unscreened departure) | `RESULT.md`, predictions table |
| +0.006 to about +0.04 at a 30 % loss inside 15 degrees of the plane | the same folder, `AMENDMENT_A2_CODE_CATALOGUE.md`, section 0 and section 3; `oort1_a2_forecast.out` |
| 0.58 +- 0.18 | `STANDING.md`, correction of 2026-10-19 |
| 65 against 106.13 (T2 = -0.3875 +- 0.0719, 5.33 sigma from no deficit), B_T = 0.026, V - B_T = +0.0355, +1.91 / +1.97 and -1.67 sigma | `closure_2026_12_03/OORT4_first_observation_selection_test/RESULT.md`, `oort4_result.json` |
| 1.069, 1.169, 0.2687, 0.2916, 2.6, 3.5 and 3.6 sigma | recomputed here from the numbers above |
