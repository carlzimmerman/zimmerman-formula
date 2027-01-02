# FLT1 frozen criteria: which flattening of the cold part near the Sun do the near-plane data favour? A one-parameter scan in the axis ratio q, from flatter than ODF1's shape through round to prolate

2027-01-01. Committed alone, before any program of this lane is written and before any number of this lane is
computed. **INFORMATION ONLY.** Every measurement used is public and was seen by the project (MPD1 to MPD6); this lane
moves no gate word and adopts nothing. G16 is graded only on blind data under G16-P. kappa = 1/2, cold share 5.41 and
L* are FITTED. Footings canonical (a0 = 9.3603e-11 m/s^2) and alt (a0 = 1.1312e-10 m/s^2), every number printed on
each, never pooled. Cold dark energy, never a particle.

## 0. Seen before this page (declared)

- MPD2: ODF1's Phi400 on 25 star-and-gas counts (376.1 to 484.2 canonical, 397.7 to 511.6 alt), baryons alone (209.3 to
  308.0). MPD5: the round reading RM-v re-derived on the same 25 counts (224.8 to 333.7 canonical, 226.5 to 336.6 alt),
  never too heavy. MPD4: ODF1 against six other teams (Bienayme 2014 at 0.35 kpc too light for ODF1; 1-kpc teams met by
  ODF1 on the light rows). MPD6: our DR4 segment Phi(0.4) - Phi(0.1) = 242.5 +- 47.4 (total), ODF1's smallest 341.6 /
  361.1, baryons alone 189.6 to 280.8.
- So the rough answer is guessable: on heavy counts little room above the baryons near the plane (round-like or rounder),
  on light counts more room (between round and ODF1), and at 1 kpc the light counts want a large column. The lane is
  information only for that reason. What is new is the continuous family, the best q and its range per count, and the
  placing of ODF1 and round on one axis.

## 1. Is any q other than ODF1's and round a reading the action on record can produce at rest? (said before numbers)

No. With the calm charge at rest, the action on record (STA1's push with the even clock, OWH14; Carl's decision of 26
Dec) makes the whole field obey one AQUAL-type equation whose only source is the ordinary matter (ODF1, section 1). It
has one solution for given stars and gas, so at rest the action produces exactly ONE shape: ODF1's flattened one
(COMPUTED there, given the FITTED constants). The round reading RM-v is a reading, not a solution (MPD5, section 4).
**Every member of the family below, q = 1 included and any best-fitting q, is POSTULATED.** A best q other than ODF1's
would say what shape the data want, not that the theory makes it. Ways the theory could make another shape (a cold part
not at rest, which CLO1 says the action as on record does not survive; or a different action) are not tried here and
are not claimed.

## 2. The family (POSTULATED), and its normalisation (stated before any number)

For each star-and-gas count and each footing:

1. Baryon field: Newton on ODF1's grid f = 1 (ODF1's `odf1_solver.py`, imported unchanged) for the count's baryons; the
   25 counts are MPD2's (five rows x {own, McKee 0.084 and Holmberg-Flynn 0.095 Msun/pc^3, each glob or loc}), built
   with MPD2's `rescaled()` imported unchanged.
2. Round profile: RM-v on that count exactly as MPD5 (`rmv_on_count` logic: M_c(<r) = r v_law(r)^2 / G - M_b(<r), with
   the count's own in-plane Newtonian pull and enclosed baryons, ODF1's `odf1_table.RMv`). rho_round(m) = (dM_c/dm) /
   (4 pi m^2), tabulated on a log grid in m (signed; no clipping).
3. Family: a spheroidal (homoeoidal) density with axis ratio q,
   rho_q(R, z) = A(q) rho_round(m), m^2 = R^2 + z^2 / q^2.
   q = 1 is round, q < 1 oblate (flatter), q > 1 prolate. Forces from the standard homoeoid integrals (Binney &
   Tremaine 2008, sec. 2.5.2):
   g_R = -2 pi G q R A int_0^inf rho_round(m(u)) du / ((1 + u)^2 sqrt(q^2 + u)),
   g_z = -2 pi G q z A int_0^inf rho_round(m(u)) du / ((1 + u) (q^2 + u)^(3/2)),
   m(u)^2 = R^2 / (1 + u) + z^2 / (q^2 + u). (At q = 1 this is G M_c(<r) / r^2, the round reading, by the shell theorem.)
4. **Normalisation:** A(q) is set so that the family's in-plane cold circular speed at the Sun equals the round reading's
   on that count and footing: R0 |g_R,q(R0, 0)| = G M_c(<R0) / R0. So every member carries the same cold share of the
   rotation curve AT R0 (the law's, as RM-v reads it); only how that cold part is shared between the plane and the
   heights changes with q. The in-plane curve at other radii is NOT matched (limit, said now). A(1) = 1.
5. Total field = the count's Newton field + the family's pull. Quantities at R0 = 8.122 kpc: P(0.4) = Phi(0.4) - Phi(0)
   (integral of -g_z, as MPD2's `phi400`), Seg = Phi(0.4) - Phi(0.1) (MPD6's segment), KZ(Z) = |g_z(R0, Z)| / (2 pi G)
   in Msun/pc^2 (as MPD4) at Z = 0.35, 0.8, 1.0, 1.1 kpc.
6. q grid: 121 values log-spaced from 0.02 to 5, plus q = 1 exactly. ODF1's effective q per count and footing,
   **q_ODF1**, is the q at which the family's P(0.4) equals ODF1's own P(0.4) on that count (MPD4's stored ODF1 numbers,
   `mpd4_results.json`, which reproduce MPD2's within 0.01 %), found by root finding to 0.1 %. It is a LABEL on the axis:
   ODF1's cold part is not a member of the family, so ODF1 itself is placed by its own numbers (section 4), not by the
   member at q_ODF1.

## 3. The data sets (quoted as in the lanes named; nothing new)

- **W-A**: Widmark et al. 2021, P(0.4) = 301.8 +- 6.0 km^2/s^2 (as MPD2).
- **W-B**: same paper, sample within 300 pc, 312.9 +- 11.2. W-B is a subsample of W-A's data: it is scored and printed
  but is NOT independent of W-A and does not enter the headline.
- **TEAMS**: MPD4's ten measurements of teams T1 to T6 (Kuijken & Gilmore 1991 1.1 kpc; Holmberg & Flynn 2004 0.8 and
  1.1; Zhang 2013 1.0; Bovy & Rix 2013 1.1; Bienayme 2014 0.35 and 1.0; Xia 2016 1.0; Guo 2020 1.0; Horta 2024 1.1),
  values and asymmetric errors exactly as `mpd4.py`'s MEAS (the upper error when the model is above). Compared with the
  model's KZ at each height for every item (these are K_z / 2 pi G under a flat rotation curve; MPD4's "smaller of KZ and
  ST" rule was made for one-sided tension and is printed as information only). chi^2 = sum of n^2. Errors are treated as
  independent. If chi^2_min / 9 > 1 for the family on a count, ALL ten errors on that count are scaled by
  S = sqrt(chi^2_min / 9) before the ranges and placements (PDG rule), and S is printed; S > 2 is flagged "poor".
- **SEG**: MPD6's own DR4 segment, 242.5 +- 47.4 (total), against the model's Seg.
- **JOINT** (information only, not in any word): W-A + TEAMS (with its S) + SEG added.

## 4. Fit, ranges, placements (per count, per data set, per footing)

- chi^2(q) on the grid; best q = the grid minimum (refined by a parabola through its neighbours); 1 sigma and 2 sigma
  ranges = where chi^2 - chi^2_min <= 1 and <= 4 (edges by linear interpolation). A range reaching the grid edge is
  printed open ("<= 0.02", ">= 5").
- A single-value set (W-A, W-B, SEG) is **usable** on a count if chi^2_min <= 4; if not, the count is listed "NO q FITS"
  and left out of that set's word. TEAMS is always usable (after S).
- **Placement:** D_ODF1 = chi^2(ODF1's own numbers) - chi^2_min; D_round = chi^2(q = 1) - chi^2_min (a negative D means
  better than every member; counts as in). "ODF1 out" if D_ODF1 > 4; "round out" if D_round > 4.
- Category of a usable count: **R** round in, ODF1 out; **F** ODF1 in, round out; **C** both in; **I** both out and best
  q between q_ODF1 and 1; **P** both out and best q > 1 (prolate); **FF** both out and best q < q_ODF1 (flatter than ODF1).

## 5. Words (per data set, per footing; then the headline)

With U usable counts and the threshold T = ceil(2U/3):
- **FAVOURS ROUND** if R >= T; **FAVOURS FLATTENED** if F >= T; **FAVOURS INTERMEDIATE** if I >= T; **FAVOURS
  PROLATE** if P >= T; **FAVOURS FLATTER THAN ODF1** if FF >= T.
- otherwise **FAVOURS ROUND OR ROUNDER** if R + P >= T; **FAVOURS FLATTENED OR FLATTER** if F + FF >= T;
  **FAVOURS NEITHER, BETWEEN** if I + (counts with both out, any best q) >= T and I >= T/2;
- otherwise **CANNOT TELL** (the split R / F / C / I / P / FF is printed).
- Also printed, as the brief's plain lines: the number of usable counts with ODF1 out and with round out.
- If U < 13 for a set, its word is **NOT EVALUABLE ON THIS SET** (fewer than half of the 25 counts fit at any q).

**Headline per footing**, from the three independent sets W-A, TEAMS, SEG: if all three give the same word, that
word; if two give the same word and the third gives CANNOT TELL or NOT EVALUABLE, the two's word; otherwise
**DATA SETS DISAGREE** (with the three words printed). If any of K1, K3, K4 fails on a footing, that footing's headline
is **NOT EVALUABLE** (the family is then not the stated one).

## 6. Known answers (must pass) and convergence

- **K1** q = 1 reproduces MPD5's RM-v P(0.4) on all 25 counts per footing within 0.5 % (`mpd5_results.json`), and MPD4's
  RM-v KZ(0.35) and KZ(1.1) on McMillan's own count within 1 % (`mpd4_results.json`, rivals).
- **K2** (the brief's check on ODF1's q) at q_ODF1 the family reproduces ODF1's own P(0.4) within 0.1 % by
  construction, ODF1's Seg within 5 % of ODF1's cold Seg share (ODF1 minus baryons alone), and ODF1's KZ(0.35) within
  15 % of its cold KZ(0.35) share, on at least 20 of the 25 counts per footing. KZ(1.1) and the ratio of upward to inward
  pull at (R0, 1.1 kpc) (ODF1: 0.47 to 0.87) are printed as information. If K2 fails, the words stand (placement uses
  ODF1's own numbers) and q_ODF1 is reported as "P(0.4)-equivalent only".
- **K3** (second, independent program for the family) for q = 0.3 and q = 2 on McMillan's own count (canonical), the
  family density A(q) rho_round(m) is put on ODF1's grid (f = 1, `cell_mass`) and solved by ODF1's Newton solver; P(0.4),
  KZ(0.35), KZ(1.1) and R0 g_R(R0, 0) of that solve agree with the integral formula within 2 %.
- **K4** normalisation: R0 |g_R,q(R0, 0)| equals G M_c(<R0) / R0 within 1e-4 for every q on the grid.
- **K5** convergence: the u-integration points and the m table doubled change P(0.4) and KZ(1.1) by <= 0.3 % at q = 0.02,
  0.3, 1, 5 on McMillan's own count (both footings). If not, the change is added to the model sigma of every set.

## 7. Sabotage controls (each must make a check fail)

- **S1** normalisation dropped (A = 1 for every q): K4 must fail.
- **S2** exponent of (q^2 + u) in g_z set to 1/2 in place of 3/2: K1 must fail.
- **S3** a0 doubled in the round profile: K1 must fail.

## 8. Tags, limits, compute

- COMPUTED (script + sha256): every model number, range, category and word. POSTULATED: the family itself (every q,
  round included). FITTED: kappa = 1/2, 5.41, L*. Quoted: every measurement (places as in MPD2, MPD4, MPD6).
- Limits said now: one radial profile (the round reading's) for every q; normalisation at R0 only; spheroids only (no
  disc-like component with its own scale height, which is what ODF1's part is closer to); errors of the 1-kpc teams
  treated as independent; Widmark's and our DR4 sets read as printed.
- One core; no ODF1 re-solve (its numbers are read from MPD3's and MPD4's stored results). No Lean file: no theorem is
  claimed. Nothing deposited.
