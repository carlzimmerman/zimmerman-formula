# DR4LFC1: correction to what the like-for-like Milky Way test can read inside 27 kpc

2026-12-02. Synthetic curves only: no Gaia DR4 data, no network, no frozen file edited. The scorer, its threshold and
the criteria of lane LFL1 are unchanged (`lfl1_score.py`, sha256 32ca3d1f...). kappa = 1/2 FITTED; footings never
pooled. Nothing here is a measurement and nothing here says the data favour the framework.

## What the record says today

- `closure_2026_11_28/LFL1_like_for_like_milky_way/RESULT.md`, title and section 3: inside 27 kpc the test "cannot come
  out for form B"; FORM B PREFERRED is "NOT SEPARABLE" (the gap "reaches 6.6" canonical and 2.6 alt as the error goes
  to zero); "form B's best outcome is a tie".
- `prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-28b_DR4_LIKE_FOR_LIKE.md`, lines 51-54: the same statement, and the
  owner was asked to deposit the test "knowing it can tie or go against you but not for you".
- The deposit DR4OC1 v1.2 (DOI 10.5281/zenodo.24641587) and the public `README.md` and `STANDING.md` carry it too.

## What is wrong with it

The precision calculation behind that statement generated every synthetic form B curve at the central visible-matter
normalisation (s = 1). The registered comparison lets the baryon scale vary across the census band and fits it
separately for each model, while the predicted halo takes the best of its four preselected masses. A form B curve at
a lower normalisation inside the registered band gives a gap above the registered threshold of 9. The bound of 6.6 was
never established across the band (the Lean lemma `LFL1.lean` takes it as a premise).

## The check (`lfc1_check.py`, output `lfc1_check.out`, run 2026-12-02T13:31:32Z)

Velocities are generated, noise-free, from the sealed canonical form B prediction at 36 published radial bin centres,
6.27 to 25.02 kpc (only the radii come from an observational table). Each case is scored by the registered functions
on both footings and at the four registered solar radii. The gap is the best predicted-halo chi-squared minus form
B's; +9 or more reads FORM B PREFERRED unless both fail the absolute-fit test. Every case includes the scorer's 2 %
model floor. A second, independent evaluation of the covariance-weighted residuals agrees to 1e-8.

| synthetic truth (form B canonical) | assigned errors | gap, canonical footing (four R0) | gap, alt footing | label, both footings |
|---|---|---|---|---|
| central, s = 1 | 1 % per point | +4.56, +4.49, +4.68, +5.00 | -1.33, -1.96, -2.74, -3.07 | LEVEL |
| interior of the band (`B1_s-/2`) | 1 % per point | +29.49, +31.65, +35.65, +38.49 | +11.74, +12.16, +13.04, +13.71 | FORM B PREFERRED |
| lower end of the band (`B1_s-`) | 2 % per point, 0.5 % common | +32.78, +33.94, +35.98, +37.34 | +11.24, +11.34, +11.54, +11.70 | FORM B PREFERRED |
| the same interior curve | 3 % to 22 kpc, 15 % beyond, 3 % common | +1.91, +1.87, +1.81, +1.76 | +0.61, +0.43, +0.11, -0.11 | LEVEL |

## What follows, in both directions

- **Corrected statement.** Inside 27 kpc the registered scorer can return FORM B PREFERRED, as well as LEVEL and
  PREDICTED HALO PREFERRED. The central curves of the original calculation fall below the threshold; other curves
  inside the registered baryon band exceed it. The assigned errors decide the label.
- **What it does not say.** This is a counterexample to an impossibility claim, built from form B's own curve as the
  truth. The probability of that label on real data is unknown. It would be a preference over the four specified halo
  masses only. The DR3 rehearsal still reads LEVEL (form B 8.29 / 7.91, predicted halo best 7.89; the NFW with two
  parameters fitted to that curve 6.62).
- **For the self-built curve.** The registered measurement file for SB1 carries errors of 3 % to 22 kpc, 15 % beyond
  and a common term (Amendment A2.8). The last row uses errors of that size and reads LEVEL on both footings. So this
  correction widens what a published analysis with errors near 1-2 % could read; it does not make a preference label
  likely for the self-built curve.
- **Against form B, unchanged.** PREDICTED HALO PREFERRED remains reachable, as the deposited result says.

## Timing, stated plainly

ESA released Gaia DR4 on 2026-12-02 at 11:00 UTC. This note and its check were committed after that. At the time of
the run no Gaia DR4 proper motion had been received by this record: the registered fetch had been refused on every
attempt, its batch cache was empty, and no `sb1_dr4.*` file existed. The counterexample was first computed on
2026-11-29 in a review that was kept local and never committed, so it has no public timestamp before today. A reader
who discounts git dates should treat this as a correction made on release day, before any Milky Way DR4 number existed
in the record.

## Owed (the owner's acts)

A dated correction in the deposit (a new version of DR4OC1) and corrected sentences in the public `README.md` and
`STANDING.md`. Until then, wherever an LFL1 label is reported, the sentence "inside 27 kpc the test cannot come out
for form B" is not to be repeated.
