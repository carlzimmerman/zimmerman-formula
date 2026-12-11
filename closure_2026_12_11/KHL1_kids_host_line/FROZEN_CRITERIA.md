# KHL1 frozen criteria: the KiDS host line, both host pictures on one raw product, with members in the forest range

2026-12-11. Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED. Cold dark energy. Committed alone, before any script or number of this lane.
`MK1/` = fable52_push/MK1_one_dust_constant, `QX10/` = closure_2026_11_06/QX10_window_hardening/iter_2_capture_dynamics,
`ONE1` and `KO1` = the lanes MK1's grader reads; FRS1 and WID1 are in closure_2026_12_10.

## 0. Question, and what has been seen

FRS1 found that a cold part with a constant comoving Jeans wavenumber k_c needs k_c of at least about 15 to 30 per Mpc
(forest, gas thermal state free) or 75 to 100 (known). The audit WID1's row Q8, the KiDS host line, says the
stiffness at z 0.3 must be at most 1.00 / 0.765 per Mpc (MK1, capped host), 0.3149 (SV5 on QX10's retained core) or
0.063 (EW2, a different action). The three numbers come from three host models and three statistics; none is a
measurement of the stiffness (MK1's own words: a degeneracy between share and stiffness). Question: put MK1's two
form-B host pictures on the one raw KiDS product with one statistic, at members inside the forest range. Does either
picture pass there, and if it does, does the same state pass the galaxy rotation rows?

Seen before freezing: the design read (provenance of the three numbers; MK1's and QX10's known answers reproduced in
scratch: capped mu 0 with neighbours, uncapped mu 0, QX10's baselines and two shifts). No statistic of any member in
either picture has been computed or seen. The design reader's and the lead's hand estimates are in section 9.

## 1. Object (fixed)

- Product and statistic: MK1's raw KiDS grader as it stands (`MK1/mk1_kids.py`, `mk1_lib.py`, ONE1's prefix read-only):
  KO1's host-free lenses at the 1.6 R_h veto with KO1's tie rule, R_s = A(outer bins 0-3) / A(inner bins 7-12), the mass
  factor k fitted on the inner window per jackknife, neighbours carrying the same profile, five shuffles subtracted;
  gates G-K1 (all, late, early: |z| <= 2), G-K2 (chi^2 <= 9.49), G-K3, unchanged. Both footings, never pooled.
- Picture (A), capped: MK1's capped profile (the action's static dust as a source of the law, total charge ending at
  the share), unchanged.
- Picture (B), retained core: QX10's n = 1 core (`QX10/qx10_i2.py`, `solve_static`), mass f_cap x 5.562 M_b with
  f_cap = 0.76, Jeans wavelength 2 pi / mu, in the law-on potential of a point host of mass k Mgal, added as a source of
  the law inside ONE1's finite capped halo (the cap counts the law's phantom only); neighbours carry the same core.
- Stiffness values at the lens epoch (per Mpc): record points 0.3149, 1, 3, 10; members 19.5, 39, 130 (k_c = 15, 30,
  100 at z 0.3). The same members at z 0 for the rotation rows: mu = 15, 30, 100.
- Mass factor band: |log10 k| <= 0.45 (the record's own values at mu 0, 2.50 and 2.11, sit inside). Strict band,
  printed beside: -0.20 <= log10 k <= 0.45 (catalogue baryonic masses low by at most 0.2 dex; nothing removes baryons).
- KiDS class of a point: PASS iff G-K1, G-K2, G-K3 all pass and k is inside the band, on that footing.
- Rotation rows on the same state: picture (A): MK1's row 5 grader (`MK1/mk1_sparc.py`) at the member's z 0 stiffness,
  unchanged; picture (B): QX10's G5 (cold mass inside R_opt at most 0.3 M_b, its reference galaxy and SPARC set) at the
  member's z 0 stiffness, unchanged. Printed beside for both: the cold mass inside R_opt in units of M_b.

## 2. Known answers (all must pass before any member is graded; else NOT EVALUABLE)

- KA1 capped, mu 0, with neighbours: z (all / late / early) -1.141 / -1.459 / -0.651, R_s 1.003, chi^2 1.915
  (canonical); -0.232 / -1.231 / +0.214, 0.847, 0.868 (alt); MK1's own tolerances (0.02, 0.005, 0.1).
- KA2 MK1's capped scan at its edge: canonical PASS at mu 1.00 and FAIL at 1.13; alt PASS at 0.7652 and FAIL at 0.8748;
  canonical mu 10: R_s 0.130 and z(all) +5.09 to the printed digits (`MK1/mk1_kids.out`).
- KA3 QX10: law-alone baselines G6 0.14171 / 0.10160; G6 shift -0.0567 / -0.0619 at wavelength 15.85 Mpc and
  -0.0149 / -0.0163 at 31.62 Mpc, to the printed digits.
- KA4 picture (B) with zero core mass equals KA1 within KA1's tolerances (same code path as the members).
- KA5 picture (B)'s core by itself: enclosed mass at the core radius pi / mu equals f_cap x 5.562 M_b to 1e-3, and at
  half that radius equals the n = 1 value (1/pi of the total) to 1e-2, for each member and each of the four lens-mass
  reference points the grader uses (or its median lens mass if it uses one).
- KA6 MK1's row 5 at its edge as `MK1/mk1_sparc.out` prints it (7.08 / 5.62), through the code path used for the members.

## 3. Mutations (separate outputs `khl1_MUT.out`, `khl1_MUT.json`; each must bite, or NOT EVALUABLE)

- M1 the core moved to a thin shell at 1 Mpc, member 39, canonical: R_s changes by at least 0.10 from the member's own.
- M2 k held at 1, picture (B), member 130, canonical: the KiDS class is FAIL (the amplitude is then off by the core).
- M3 MK1's M-SIGN on picture (A) at mu 1.00 canonical, with MK1's own bite rule.
- M4 core mass doubled, picture (B), member 130, canonical: fitted k falls by a factor between 1.5 and 2.5.

## 4. Brackets (members only, picture (B); and picture (A) only where its primary class is PASS)

f_cap 0.25 and 0.05; veto 1.3 R_h; outer bins 0-2 only. A member's class is FRAGILE if the veto or outer-bin bracket
changes it. The f_cap brackets are printed as their own rows (they are different amounts of cold mass, not a
systematic of one amount) and set no word.

## 5. Words

Per picture and member, on both footings: KiDS class (section 1) and rotation class (row 5 or G5).
- **KIDS HOST LINE MOVES INTO THE FOREST RANGE (a hit awaiting re-check, not a pass)**: in picture (A) or (B) at the
  primary settings some member passes KiDS and the rotation row on both footings.
- **KIDS DOES NOT BIND THE MEMBERS; THE ROTATION ROW DOES**: some member passes KiDS on both footings in a picture, and
  no member passes both KiDS and the rotation row.
- **KIDS HOST LINE LOOSENS, STILL BINDS**: no member passes KiDS on both footings in either picture, and some record
  point above the record's edge (3 or 10) passes KiDS on both footings in a picture.
- **KIDS HOST LINE HOLDS**: none of the above.
- Suffix **K-FRAGILE** if the passes that set the word need k outside the strict band; suffix **FRAGILE** if a
  section 4 bracket changes the class that sets the word.
- **NOT EVALUABLE** if a known answer fails or a mutation does not bite.
- Printed beside, no word: every point's z values, R_s, chi^2, k, both bands; the f_cap rows; the cold mass inside
  R_opt and inside the inner window's edges per member.

## 6. Compute (fixed)

One thread per process, `nice -n 15`, at most three processes at once, part files per point so the run resumes, SIGTERM
between points; about 160 s and 1.6 GB per point by MK1's log; outputs and part files in this folder only (MK1's and
ONE1's scripts write next to themselves: copy or redirect, never write there).

## 7. Limits fixed in advance

- Statics only: both pictures assume the cold part has settled into a static state around each host; capture history
  and its fraction are inputs (f_cap from QX10's single-fluid capture), not derived for these members.
- One lens epoch (z 0.3) for all lenses; catalogue masses with no hot gas; k absorbs the absolute calibration, so the
  amplitude is weakly graded by design (the bands are the lead's, not the record's).
- Picture (B) is a construction on the record's parts, not a solution of the action's static equation; picture (A) is.
- A pass here is not a pass of the theory: it says a row does not exclude a member in a picture. Clusters, the seam
  theorem and the other requirements of WID1 are not graded.

## 8. Files

`khl1.py`, `khl1_parts/`, `khl1.out`, `khl1.json`, `khl1_MUT.out`, `khl1_MUT.json`, `run_khl1.txt`, `NUM_RESULT.md`.

## 9. Disclosed before freezing

- Design reader's hand estimate: picture (A) fails at every member (R_s about 0.1 against the data's 0.81, as at mu 10
  in the record); picture (B) may pass the KiDS shape with k about 0.4 to 0.5 and fail the rotation row.
- Lead's arithmetic: the core radius pi / mu is 161, 81 and 24 kpc for the three members at z 0.3 (209, 105, 31 kpc at
  z 0). For the stiffest member most of the 4.23 M_b sits inside galaxy radii (about 2.6 M_b inside 16 kpc), so the
  rotation row should fail; for the softest the core is diffuse at galaxy radii (about 0.01 M_b inside 16 kpc), so the
  rotation row may pass, while its edge lies inside the lensing inner window, which should distort R_s. The lead
  expects the second or fourth word and does not expect the first, but the softest member is not settled by hand.
