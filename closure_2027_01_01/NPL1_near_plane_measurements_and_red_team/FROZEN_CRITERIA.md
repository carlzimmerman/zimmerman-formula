# NPL1 frozen criteria: do SEVERAL independent teams' measurements of the vertical pull below about 0.6 kpc at the Sun exclude ODF1's flattened cold shape, or only one? And how large a bias of the phase-spiral method is plausible?

2027-01-01. Committed alone, before any paper of part A is collected for this lane, before the list of teams is drawn
up, before any program of this lane is written and before any new model number of this lane is computed.
**INFORMATION ONLY.** Every measurement is public and the ODF1 side was seen in MPD1, MPD2, MPD4, MPD5 and MPD6; this
lane moves no gate word. G16 is graded only on blind data under G16-P. kappa = 1/2, cold share 5.41 and L* are FITTED.
Footings canonical (a0 = 9.3603e-11 m/s^2) and alt (a0 = 1.1312e-10 m/s^2), every number printed on each, never pooled.
Cold dark energy, never a particle.

## 0. Why this lane, and what was seen before this page (declared)

MPD2 found that Widmark et al. 2021's phase-spiral potential at 400 pc (301.8 +- 6.0 km^2/s^2) excludes ODF1's flattened
cold shape on all 25 star-and-gas counts, both footings. MPD4 found one more team close to the plane (Bienayme et al.
2014, K_z / 2 pi G = 44.2 (+2.3/-2.9) Msun/pc^2 at 0.35 kpc) above 3 sigma on 24 of 25 (canonical) and 25 of 25 (alt)
counts, while at 1 to 1.1 kpc six teams allow the shape on the lighter counts. MPD6 (our own DR4 Jeans, not a published
team) gave CANNOT TELL (+2.1 / +2.5 total sigma). The question: is the near-plane exclusion one team's, or several?

Seen before this page (by the writer, in the project's pages): every number in MPD1, MPD2, MPD4, MPD5, MPD6 RESULT.md,
including MPD4's list of measurements and its "left out" list (Widmark & Naik 2024 without errors; Guo+2024 figure only;
Bienayme+2024 45.4 at 0.5 kpc without an error on K_z; Nitschai+2021; Hagen & Helmi 2018 at 1.5 kpc; Salomon+2020 and
Cheng+2024 figures only; Sivertsson+2022 mocks; Korchagin+2003 42 +- 6 at 0.35 kpc, quoted by others). The writer knows
the literature in general (that later phase-spiral papers by Widmark and co-workers, by Guo and co-workers, and by others
exist; that many near-plane papers give only a midplane or dark density), but has read no paper's numbers for this lane.
ODF1's smallest Phi(0.4) over the 25 counts (376.1 canonical, 397.7 alt) and its K_z at 0.35, 0.8, 1.0, 1.1 kpc are known
from MPD2 and MPD4. So the margin at 400 pc (about 25 %) is known before part B; part B's bias estimate is information.

## 1. Order of work (fixed)

1. This page, committed alone.
2. Part A collection: papers read; the table of entries (ENTRIES.md, with places) committed alone, BEFORE any model
   number at a new height is computed. Once ENTRIES.md is committed, no entry is added, dropped or changed; a later find
   goes to DEPARTURES.md as POST_HOC, is printed, and cannot turn a word.
3. Program (npl1.py) and run; result (RESULT.md); part B (RED_TEAM.md) may be written in parallel with 2 and 3.

## 2. Which measurements count (part A)

- **Quantity.** A TOTAL vertical quantity at the Sun's radius, from stellar kinematics: the potential difference
  P(z) = Phi(R0, z) - Phi(R0, 0) (or between two heights), the vertical force K_z(z) (or K_z / 2 pi G), or the total
  surface density Sigma(|z| < Z). Not: a midplane density alone (MPD1's domain), a dark density under an assumed baryon
  model or halo, a global fitted model's mass, a value only in a figure.
- **Height.** 0 < z <= 0.6 kpc. If a paper gives several heights, the one nearest 0.4 kpc (tie: the lower).
- **Years.** Published (arXiv) 2015 to 2026. Bienayme+2014 (MPD4's T4) is included by name as MPD4's near-plane entry
  (it is the only reason this lane exists besides Widmark); Korchagin+2003 and earlier are information only.
- **Error.** Printed in the text or a table (statistical and systematic added in quadrature when both are printed). No
  printed error: information only, printed beside with a nominal 5 %, never counted.
- **Derived numbers.** If a paper prints a fitted profile with best-fit parameters (not the quantity itself), the value
  at the entry height may be computed from the printed parameters ONLY if the paper also prints the error of a derived
  quantity at or near that height; otherwise information only.
- **One value per paper per data set.** The value quoted in the abstract; else the paper's first-listed full-sample
  value; else the median of its samples' values with the median of their errors. Never the sample most or least
  favourable to the model.
- **Teams.** Papers share a team when they share a first author, or when the first author of one is an author of the
  other. Such papers are ONE team. Within a team, one entry per data set (e.g. Gaia EDR3 and Gaia DR3 are different data
  sets; one survey's two releases are different data sets). **Independent teams** for the words must also differ from
  each other in method or in data set (two author groups running the same method on the same catalogue with a shared
  code count as one; this is judged from the papers' own statements and recorded in ENTRIES.md).
- MPD3 and MPD6 (our own) are printed beside, never counted.

## 3. The model side

- ODF1's flattened shape on MPD2's 25 star-and-gas counts per footing (five rows x {own, McKee 0.084 glob, McKee loc,
  Holmberg-Flynn 0.095 glob, HF loc}), solved by MPD4's `solve_field` (ODF1's `S.solve`, grid f = 1), programs of MPD2
  and MPD4 imported unchanged. Each entry is compared at ITS OWN height, computed on the solved field (no interpolation):
  P by the integral of -g_z from 0 to z (801 points), KZ = |g_z| / 2 pi G, ST by Gauss's law with the radial term (MPD4's
  `quantities` formulas). A quantity printed as a surface density uses MPD4's Sigma rule: the smaller n of KZ and ST.
- Baryons alone (Newton) on the same counts; the round reading RM-v (MPD5's construction on each count) and the record's
  predicted halos (MPD5's `halo_on_count`, four M200) at the same heights. Rivals are information only, no word.

## 4. Score and words (per footing; never pooled)

n = (model - value) / sigma, sigma on the side facing the model. An entry **excludes on a count** when n >= 3.
A **team excludes** when EVERY one of its entries excludes on at least 20 of the 25 counts.
A team is **resolving** when, for every one of its entries, sigma (facing the model) <= (ODF1 minus baryons alone at that
height, smallest over the 25 counts) / 3, i.e. the entry could exclude the cold part on its own.
Q = number of independent teams that exclude.

- **ODF1 EXCLUDED BY SEVERAL TEAMS**: Q >= 3.
- **ODF1 EXCLUDED BY TWO TEAMS**: Q = 2 (a refinement of the brief's "one team" word, fixed here).
- **ODF1 EXCLUDED BY ONE TEAM**: Q = 1.
- **CONSISTENT**: Q = 0, at least three independent resolving teams, and on at least one count no counted entry has
  abs(n) >= 3.
- **CANNOT TELL**: anything else (fewer than three resolving teams, or Q = 0 with a tension on every count).

Printed beside (information): every n on every count; the count most generous to ODF1; teams' counts of exclusion; the
rivals' n; and two readings that cannot turn the word:
- **R2 (with part B's systematic).** Each entry's sigma combined in quadrature with s x value, where s is part B's
  plausible bias fraction for that entry's method class (phase spiral; Jeans or distribution function), taken from the
  mock and simulation tests part B finds (the largest well-documented bias of the method class, not tuned to ODF1). The
  words are read again under R2.
- **R3 (the shift needed).** For each entry, the fractional upward shift of the measured value that would bring ODF1
  below n = 3 on 6 or more counts (so that the team no longer excludes), on each footing.

## 5. Known answers, convergence, sabotage

- **K1** ODF1 on McMillan's own count, f = 1: P(0.4) = 460.0 (canonical) and 482.9 (alt), Newton 308.0, each to 0.5 %
  (MPD2).
- **K2** KZ at 0.35 kpc on McMillan's own count (Newton, canonical, alt) equals MPD4's stored value to 0.5 %.
- **K3** RM-v on McMillan's own count: P(0.4) = 333.7 (canonical) and 336.6 (alt) to 1 % (MPD5).
- **K4** Widmark+2021 W-A (301.8 +- 6.0), if it is an entry, gives MPD2's smallest n: +12.4 (canonical), +16.0 (alt)
  on the "high, McKee glob" count, to 0.2.
- **K5 convergence**: the count most generous to ODF1 on each footing re-solved on grid f = 2; if any scored model
  quantity changes by more than 3 %, that change is added in quadrature to every sigma of that footing and the words are
  read again.
- **Sabotages (must bite):** S1 a0 doubled in the ODF1 solve (K1 must fail); S2 every entry height doubled (K2 must
  fail, since KZ is then taken at 0.7 kpc); S3 the sign of n flipped (K4 must fail). One that does not bite makes the
  lane NOT SOUND (numbers still printed).

## 6. Part B (red team of Widmark+2021)

From papers that tested the phase-spiral method (mocks in simulations, time-varying discs, selection, the one-
dimensional cylinder, steady bulk), record each reported bias of the inferred potential or surface density with its
size, the test, and the place. Give one plain plausible bias range for Phi(400 pc) (or the nearest quantity tested),
state whether a bias of that size and sign would bring ODF1's smallest Phi(0.4) (376.1 / 397.7) within 3 sigma of the
measurement, and feed s to R2. Reported biases are quoted, not re-derived.

## 7. Tags

COMPUTED (scripts + sha256), FITTED (kappa, 5.41, L*), quoted (measurements, with places). No theorem is claimed; no Lean
file. Departures go in DEPARTURES.md; a line changed after a number is seen is POST_HOC and cannot turn a word.
