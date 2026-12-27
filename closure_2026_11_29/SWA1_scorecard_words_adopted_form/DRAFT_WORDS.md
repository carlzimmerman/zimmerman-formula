# SWA1 DRAFT: the scorecard's words for the adopted form. NOT PLACED

**A proposal for the owner to approve, amend or reject. Five of the 45 words would change; no scorecard word has been
changed.**

**Note 2026-11-29, night: PLACED as drafted.** The owner approved this draft ("Yes, place them";
`closure_2026_11_29/OWNER_DECISION_2026-11-29c_SCORECARD_WORDS_ADOPTED_FORM.md`), and the scorecard now carries these
words. The text below is the draft as approved; this note is the only change since (the decision file's hash is of the
draft without it). `swa1_check.py --placed` (output `swa1_check_PLACED.out`) checks that the live scorecard carries
the proposed word on every row and the proposed counts.<br><br>**Note 2026-12-27.** On Carl's decision of that date (`closure_2026_12_27/DSB2_satellites_with_the_short_range_stiffness/CARLS_DECISION_2026-12-27_ROW_35_FAILS.md`) row 35's word changed from NO POWER to FAILS on the live scorecard, and later the same day row 37's from PASSES to NO POWER (`closure_2026_12_27/DSB2_satellites_with_the_short_range_stiffness/CARLS_DECISION_2026-12-27_ROW_37_NO_POWER.md`). The draft below is left as it was; `--placed` now reads the scorecard as it was placed on 29 November, by its git blob.

2026-11-29. Drafted by the lead on the owner's "Yes, draft them". The scorecard
(`closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md`) placed its words for the crossing-speed joint with FZS1's
junction. Rule 6 is now the third caustic with XJ1's exact junction: "**Rule 6 of form B is adopted, with the integer
k = 3.**" [S18] This file proposes the word each row would carry for that form. It grades nothing new, computes
nothing and relabels no lane: every proposed word rests on a committed lane result. Footings are canonical / alt, never
pooled; a single word means both. Cold dark energy is a gravitating field component, not a particle. Kappa = 1/2 and
the share 5.41 are FITTED. Nothing here says the data favour the framework. Every phrase in double quotes with an id
is checked against its file by `swa1_check.py` (output `swa1_check.out`; wrong twin `swa1_check_MUTATE.out`).

## 1. How each word is proposed

The scorecard's fixed list of eight words is kept. The same five rules are applied to every row, in both directions.

1. **Untouched by rule 6.** Constants, linear cosmology and systems faster than v* (which keep the reference layout):
   the word stays.
2. **Inside R_3, or within 0.02 dex of the law** (census RSC1): the form is the law there, so the word stays.
3. **Graded with the third-caustic layout** (XJ1, the blind XJ1R, WLJ2, and today's RGD1, RGE1, RGK1): the word
   follows that lane's frozen reading.
4. **Post hoc readings set no word.** A reading that exists only post hoc gives neither a pass nor a fail; the word is
   what the frozen reading supports.
5. **An instrument that failed its own known answer gives NO POWER,** whichever way its comparison points. The
   comparison is carried in the note. No-power rows that were not re-read keep NO POWER.

## 2. The five words that would change

| row | now | proposed (canonical / alt) |
|---|---|---|
| row 25, weak-lensing amplitude | NO POWER | FAILS |
| row 21, forest at matter level | PASSES TRIVIALLY | PASSES / FAILS |
| row 24, matter-power redistribution | PASSES TRIVIALLY | PASSES / NO POWER |
| row 12, KiDS by type | NOT GRADED FOR THIS FORM | NO POWER |
| row 13, KiDS host-free lenses | NOT GRADED FOR THIS FORM | NO POWER |

- **Row 25: FAILS.** The scorecard already says so: "Under the exact junction the placement would be FAILS; that
  change is the owner's decision." [S19] WLJ2 graded the row with XJ1's layout:
  "| Row 25 summary (WLJ1's gate rule) | ROW FAILS WITH THE EXACT JUNCTION | ROW FAILS WITH THE EXACT JUNCTION |" [S01].
  - Like for like: the reference, a cold component fitted to the CMB with no layout of ours in it, fails one of the two
    failing gates alone. It "itself reads GAP STAYS on KL1's DES row (+2.16 / +2.11), so KL1 fails for a reason the
    layout does not create." [S02]
  - On the other gate (CO2's shear row) the reference sits at p = 0.0032 / 0.0032 against the 3 sigma line of 0.0027.
    The layout moves it to 0.0022 / 0.0013, across the line, and that crossing is fragile under CO2's brackets.
  - Raw KiDS sits 5.41 widths from the reference's pinned amplitude; the layout adds 0.35 / 0.45 of a width.
  - So the word is a fail, most of which any cold component fitted to the CMB carries. WLJ2 is not blind.
- **Row 21: PASSES / FAILS.** Under the earlier joint the split equalled the reference at this gate. At the third
  caustic it does not: "| Ec3 | 2.87 PASS | 6.37 FAIL |" [S04] against a gate at 4. This is the older gate: the
  "record has graded the forest row at flux level since FRZ4; the matter-level number multiplies the data by a matter"
  [S05] power ratio. Row 22 is the observable, and it holds.
- **Row 24: PASSES / NO POWER.** "| Row 24 summary | ROW HOLDS WITH THE EXACT JUNCTION | NOT RESOLVED (the word depends
  on the radius): Ec3 NO VERDICT (C5 TENSION, d_cold 4.85); Ec2, E0.5, E0.75, E1 HOLD |" [S03] At the third caustic the
  form no longer equals the reference, so the pass is no longer trivial. It is not a hit either: the full law layout
  holds the same gates. On alt 4.85 lies between the hold line (4) and the fail line (9).
- **Row 12: NO POWER.** KO2's own label is "**KO2: NO VERDICT for late types and NO VERDICT for early types, on both
  footings (canonical / alt).**" [S08], because one known answer failed, and
  "- **Without KA-3b the label would still be NOT SEPARATED for both types** under the frozen bracket rule." [S09]
  RGK1 re-ran KO2's reported comparison with the adopted layout:
  "| 12 early types | canonical | LAYOUT MISSES (data above) | - | READING UNCHANGED |" [S07]. The early types sit 4.9
  widths above the layout (3.2 in the untied design) and 7.3 below the law's own field. The late types are consistent
  with it, fragile. By rule 5 neither the late types' agreement nor the early types' miss sets a word.
- **Row 13: NO POWER.** "| 13 host-free (ONE1) | canonical | **NO VERDICT** (KA-N failed) | KiDS host-free: PASSES |
  READING UNCHANGED (post hoc) |" [S10] The frozen run's neighbour kernel failed its known answer, so there is no frozen
  verdict; the passing label is post hoc (rule 4).

## 3. All 45 rows

| # | row | now | proposed (canonical / alt) | changes | basis for the adopted form |
|---|---|---|---|---|---|
| 1 | SPARC rotation curves | EQUALS THE LAW | EQUALS THE LAW | - | Inside R_3: 0 of 175 galaxies reach beyond it (largest ratio 0.81). The law's halo is unscaled there, so this is now exact. |
| 2 | Solar System | EQUALS THE LAW | EQUALS THE LAW | - | Inside R_3 (r / R_3 0.20). |
| 3 | What is not baryons, by shape | EQUALS THE LAW | EQUALS THE LAW | - | Inside R_3 (the SPARC sample). |
| 4 | Massive SPARC spirals (above v_stiff, below v*) | EQUALS THE LAW | EQUALS THE LAW | - | Inside R_3, and all below v*. |
| 5 | RC100 coverage at 2.2 R_e | FAILS ON COVERAGE ONLY | FAILS ON COVERAGE ONLY | - | XJ1: every disc below v* stays inside R_3 at 2.2 R_e; the fail is still the 10 / 2 discs above v*(z). |
| 6 | RC100 discs under the reference layout | NO POWER | NO POWER | - | Untouched: above v* the form keeps the reference. |
| 7 | Resolved z about 2 discs above v* | NO POWER | NO POWER | - | Untouched: above v*. |
| 8 | Resolved discs below v* | DEPENDS ON AN UNTESTED ASSUMPTION | DEPENDS ON AN UNTESTED ASSUMPTION | - | Inside R_3 (R_max / R_3 at most 0.35), so the law's reading carries. |
| 9 | ALPAKA ring curves | NO POWER | NO POWER | - | Not re-read. |
| 10 | ALMA limit on one disc | NO POWER | NO POWER | - | Not re-read. |
| 11 | KiDS early-type lenses at 1.6 R_h (G4) | PASSES | PASSES | - | XJ1 at the third caustic: early-type z +0.57 / +1.04, a pass. The lower edge of f is gone. The blind SRH1R reads NO VERDICT, as before. |
| 12 | KiDS by type, neighbours modelled | NOT GRADED FOR THIS FORM | NO POWER | yes | RGK1 re-graded it. KO2's own label is NO VERDICT (a known answer fails). The comparison is carried here: early types 4.9 widths above the layout, late types consistent and fragile. |
| 13 | KiDS host-free lenses | NOT GRADED FOR THIS FORM | NO POWER | yes | RGK1 re-graded it. As frozen NO VERDICT (canonical) and not completed (alt): a kernel failed its known answer. Post hoc it passes on both, fragile on alt. |
| 14 | X-COP amount, one-sided ceiling | PASSES TRIVIALLY | PASSES TRIVIALLY | - | Untouched: clusters are above v*. |
| 15 | X-COP amount, two-sided | DEPENDS ON AN UNTESTED ASSUMPTION | DEPENDS ON AN UNTESTED ASSUMPTION | - | Untouched: clusters are above v*. |
| 16 | X-COP radial shape | PASSES TRIVIALLY | PASSES TRIVIALLY | - | Untouched: clusters are above v*. |
| 17 | Groups, f_ret at R500 | NO POWER | NO POWER | - | Not re-read. |
| 18 | Groups to turnaround | NO POWER | NO POWER | - | Not re-read. |
| 19 | The Bullet | DEPENDS ON AN UNTESTED ASSUMPTION | DEPENDS ON AN UNTESTED ASSUMPTION | - | Untouched: a cluster above v*. |
| 20 | Outer cluster shear | FAILS | FAILS | - | Untouched: clusters keep the reference these lanes graded. |
| 21 | Forest at matter level | PASSES TRIVIALLY | PASSES / FAILS | yes | XJ1 at the third caustic: 2.87 / 6.37 against the gate at 4; the blind XJ1R finds the same numbers. The older gate, with no gas physics. |
| 22 | Forest at flux level | PASSES | PASSES | - | XJ1 at the third caustic holds (0.512 / 0.691). The blind XJ1R holds too, fragile to the gas smoothing scale. The charge-conserving layout fails (BJ1). |
| 23 | CMB peaks, CMB lensing, growth | PASSES TRIVIALLY | PASSES TRIVIALLY | - | Untouched: linear cosmology. |
| 24 | Matter-power redistribution | PASSES TRIVIALLY | PASSES / NO POWER | yes | WLJ2 at the third caustic: holds on canonical; on alt 4.85, between the hold line 4 and the fail line 9, so no verdict. Not blind; the full layout holds there too, so not a hit. |
| 25 | Weak-lensing amplitude | NO POWER | FAILS | yes | WLJ2 at the third caustic: fails by WLJ1's gate rule on both footings. The reference alone fails one of the two failing gates. Not blind. |
| 26 | Flat a0 at z 2.33 | EQUALS THE LAW | EQUALS THE LAW | - | Not re-read. Rule 6 does not enter: the row is about a0 staying constant. |
| 27 | Halo stars directly, 20 to 80 kpc | DEPENDS ON AN UNTESTED ASSUMPTION | DEPENDS ON AN UNTESTED ASSUMPTION | - | Inside R_3 (r / R_3 0.80). |
| 28 | Halo stars with the slope measured from RR Lyrae | DEPENDS ON AN UNTESTED ASSUMPTION | DEPENDS ON AN UNTESTED ASSUMPTION | - | Inside R_3 (r / R_3 0.80). |
| 29 | DESI shape-measuring curves | EQUALS THE LAW | EQUALS THE LAW | - | Inside R_3 (to 80 kpc). |
| 30 | Outer masses, 100 kpc and beyond | EQUALS THE LAW | EQUALS THE LAW | - | Beyond R_3. The layout's mass stays within 0.026 / 0.054 dex of the law's out to 273 kpc. XJ1's post hoc reading: median pulls +1.40 and +0.75 / +1.47 and +0.86 (the law: +1.39 and +0.85 / +1.57 and +1.18). |
| 31 | DESI DR2 enclosed-mass profile | EQUALS THE LAW | EQUALS THE LAW | - | Inside R_3 (to 82 kpc, r / R_3 0.82). |
| 32 | Inner stellar mass the curve needs | EQUALS THE LAW | EQUALS THE LAW | - | Inside R_3. |
| 33 | Hot halo gas | EQUALS THE LAW | EQUALS THE LAW | - | Inside R_3. |
| 34 | LMC reflex | EQUALS THE LAW | EQUALS THE LAW | - | To 120 kpc, just beyond R_3: within 0.012 / 0.003 dex of the law. |
| 35 | MW ultra-faints, M31 bright dwarfs | NO POWER | NO POWER | - | RGD1: every label unchanged. The owner's word of 2026-11-14 stands. The medians stay high, so this is not a pass. |
| 36 | DF2, DF4, NGC 147, IC 1613 | FAILS | FAILS | - | RGD1: every label unchanged. Tides cannot reach the four. |
| 37 | Coma UDGs, MW classical dwarfs | PASSES | PASSES | - | RGD1: every label unchanged. |
| 38 | Wide binaries (Gaia DR4, due 2026-12-02) | EQUALS THE LAW | EQUALS THE LAW | - | Inside R_3. Gaia DR4 is due 2026-12-02. |
| 39 | Euclid lenses at the law's ceiling | EQUALS THE LAW | EQUALS THE LAW | - | RGE1: every gate keeps its word. A slow lens is within a median 0.0025 / 0.0018 dex of the law. One gate is now fragile on both footings. |
| 40 | Wide lenses break the ceiling | DEPENDS ON AN UNTESTED ASSUMPTION | DEPENDS ON AN UNTESTED ASSUMPTION | - | RGE1: every graded gate unchanged; the break stays. As frozen the row reads open through an error in RGE1's own criteria. |
| 41 | Wide-lens extra mass as hot gas | EQUALS THE LAW | EQUALS THE LAW | - | RGE1: unchanged, by a bound. The gas lanes were not re-run. |
| 42 | kappa = 1/2 | NOT GRADED FOR THIS FORM | NOT GRADED FOR THIS FORM | - | A constant, FITTED. |
| 43 | The share 5.41 | NOT GRADED FOR THIS FORM | NOT GRADED FOR THIS FORM | - | A constant, FITTED. |
| 44 | f | NOT GRADED FOR THIS FORM | NOT GRADED FOR THIS FORM | - | Not a number of the adopted form. The integer k = 3 replaces it, chosen by looking. |
| 45 | R_fold | NOT GRADED FOR THIS FORM | NOT GRADED FOR THIS FORM | - | A construction (FLD1's shells). R_3 rests on it. |

Sources quoted for rows that keep their word:

- Rows 1 to 4: "point beyond the third caustic (largest ratio 0.77, UGC00128; 0.81 at mass-to-light 0.3, UGC09133), the
  second" [S17] (0 of 175 galaxies).
- Row 11: "PASS on both footings at every radius of this lane. Early-type z: 0.5 R_fold +0.64 / +1.09; third caustic
  +0.57 /" [S16] +1.04.
- Row 22: "| third caustic | CAUSTIC 3 HOLDS, BLIND, FRAGILE (lam_x0.5) | CAUSTIC 3 HOLDS, BLIND, FRAGILE (lam_x0.5) |"
  [S06].
- Row 30: "median field stars +1.40, satellites and streams +0.75" [S15] at the third caustic, against "median field
  stars +1.39, satellites and streams +0.85" [S21] for the law (canonical).
- Rows 35 to 37: "# RGD1 RESULT: scorecard rows 35, 36 and 37 under the adopted rule 6. LABELS UNCHANGED on every row
  and footing" [S11].
- Rows 39 to 41: "| **39** Euclid lenses at the law's ceiling | **ROW READING UNCHANGED UNDER THE ADOPTED RULE,
  FRAGILE** (G3 Q2 on both footings) | same |" [S12];
  "| **40** Wide lenses break the ceiling | **ROW READING OPEN** (G7's frozen bound reads COULD CHANGE, because the
  bound read the wrong column; every graded gate is UNCHANGED) | unchanged: the rebuilt G7 moves by 0.002 |" [S13];
  "| **41** Wide-lens extra mass as hot gas | **ROW READING UNCHANGED UNDER THE ADOPTED RULE** (a bound, not a
  re-run) | same |" [S14].

## 4. Counts, now and proposed

- Now (both footings): EQUALS THE LAW 14; NOT GRADED FOR THIS FORM 6; NO POWER 8; FAILS 2; PASSES TRIVIALLY 5; DEPENDS ON AN UNTESTED ASSUMPTION 6; PASSES 3; FAILS ON COVERAGE ONLY 1. Total 45.
- Proposed, canonical: EQUALS THE LAW 14; NOT GRADED FOR THIS FORM 4; NO POWER 9; FAILS 3; PASSES TRIVIALLY 3; DEPENDS ON AN UNTESTED ASSUMPTION 6; PASSES 5; FAILS ON COVERAGE ONLY 1. Total 45.
- Proposed, alt: EQUALS THE LAW 14; NOT GRADED FOR THIS FORM 4; NO POWER 10; FAILS 4; PASSES TRIVIALLY 3; DEPENDS ON AN UNTESTED ASSUMPTION 6; PASSES 3; FAILS ON COVERAGE ONLY 1. Total 45.

Under the proposal two rows differ between the footings (21 and 24); today none does.

## 5. What gets firmer without a word changing

- **The law's rows are exact.** The scorecard's correction of 2026-11-14 says that "membership below the crossing speed
  alone does not establish the inherited" [S20] EQUALS THE LAW entries, because the earlier junction rescaled the inner
  halo. The adopted rule leaves the law's halo unscaled inside R_3. Rows 1, 2, 3, 4, 29, 31, 32, 33 and 38 lie inside
  it, so for them the correction no longer applies.
- **The forest at flux level rests on a blind build.** Under the earlier joint its pass was a hit that the blind build
  did not confirm as a label. At the third caustic the blind XJ1R holds, fragile to the gas smoothing scale.
- **Row 11 no longer sets a lower edge.** f is not a number of the adopted form (row 44).

## 6. What stays against the form

- FAILS: outer cluster shear (20), the four low dwarfs (36), the weak-lensing amplitude (25, proposed), and on alt the
  forest at matter level (21, proposed).
- FAILS ON COVERAGE ONLY: the discs above v*(z) at z about 2.2 (5).
- Not a pass: the ultra-faints and bright M31 dwarfs (35), whose medians stay high; the early-type KiDS stacks (12),
  4.9 widths above the layout; the wide Euclid lenses (40), which still break the ceiling.
- Rule 6 is a drawn profile that the clock's own flow does not supply, and it is not derived.

## 7. Judgment calls the owner may want to make differently

- **Row 12.** Proposed NO POWER by rule 5. The stricter word is FAILS: the early-type miss holds in both designs, on
  both footings and under both R_3 brackets. If rule 5 is dropped for this row, FAILS is the word.
- **Row 13.** Proposed NO POWER by rule 4. The looser word is PASSES, which would rest on a post hoc reading.
- **Row 21.** Proposed PASSES / FAILS. The alternative is to retire the row, since the record grades the forest at
  flux level; that would remove a pass on canonical and a fail on alt together.
- **Row 30.** Kept EQUALS THE LAW although its radii lie beyond R_3: the layout's mass is within 0.026 / 0.054 dex of
  the law's and XJ1's pulls barely move. PASSES would rest on a post hoc reading.
- **Words the adoption does not touch were not re-opened.** One of them is row 11, which keeps PASSES as placed on
  2026-11-13 although its blind build reads NO VERDICT.

## 8. What approval would do

On the owner's approval the lead would place these words in the scorecard's table for rows 12, 13, 21, 24 and 25,
update its counts and three lists, add one dated paragraph, re-run its audit, and add dated notes to the closure
statement and the form statement. Nothing would be deposited: a paper version carrying the adopted rule needs its own
go.

Kappa = 1/2 FITTED. Rule 5 and rule 6 are rules, not solutions of the action. Not a derived closure.
