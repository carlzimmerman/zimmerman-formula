# GLN1 independent review (DRAFT kit, NOT PUBLISHED)

Reviewer: an independent agent session that did not write the kit. Read: the note's TeX and body, FROZEN_CRITERIA,
README, facts (by key), GLN1_sources.py, GLN1_build.py (parts), GLN1.lean (theorem list and literals), GLN1_audit.py
(A2, A11, A12 and the gate list) and its outputs, GLN1_publish.py (gates in full), GLN1_publish_refusal_test.py (guards and
cases) and its output, GLN1.zenodo.json, the archive manifest. Lanes, all unchanged between the pin 38e43279fa and the
working tree (checked with `git diff 38e43279fa --` on each folder): QAC1 (criteria, amendment A1, RESULT, RED_TEAM,
DEPARTURES, qac1_dr4.out, qac1_redteam_vc.py / .out), QAC2 (RESULT, DEPARTURES, qac2_run.out), QAC3 READ.md, QAC4
PRIOR_ART.md, MWD1 (RESULT section 5, DEPARTURES D4, run/vc_r0_info.out, run/mwd1_vc_r0_info.py, the VSUN constant in
run/mwd1_run.py and SB1's sb1_curve.py), DR4MJ1 (FROZEN_CRITERIA, RESULT), MWR1 (RESULT, mwr1_run.out), DR4MWV1
BLIND_RERUN.md (the 229.15 +- 9.80 line), and the WBD1 review for form. Every cited commit was checked with
`git merge-base --is-ancestor <c> origin/main` and `git show --name-only`. No kit file was edited; nothing in the
repository was run; no network; no token. My own arithmetic was a few lines of Python outside the repository and is
marked **[reviewer]**.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## Overall judgement

The note copies its numbers faithfully. I recomputed every Table 1 entry, both R0 rows, the conversions, the speeds, the
shares and the QAC2 figures, and each matches its lane file to the printed rounding. The comparison is like for like in
one important respect: it compares the component towards the Galactic centre (g_R, a_X) with V_c^2/R0, not the
amplitude. The problems are in what the note leaves out and in how it weights things:

1. It does not say that the measurement it quantifies produced a frozen label unfavourable to the project's own law. Nor
   does it say that the record uses this excess as its reason to set that measurement aside (finding 1).
2. It hides an earlier record value for the same self-built V_c(R0) whose error is three times larger. That value moves
   the lower end of the sigma range from 3.6 to 2.7 (finding 2).
3. None of its three error treatments includes the large-scale astrometric systematic that its own sources point to. That
   systematic is of the size of the excess. The summary still leads with an 11.7 sigma upper end (finding 3).
4. The summary turns QAC2's NO WORD into a finding (finding 4).

Several prior-art statements are given more weight than their sources give them (findings 6, 8), and the two
expectations are not on the same solar frame (finding 5).

Counts: MUST FIX 4, SHOULD FIX 13, OPTIONAL 10.

## Findings

### MUST FIX

**1. QAC1's frozen labels are described as "models of the Galaxy"; that one of them is the record's own law, and that it
read EXCLUDED, is not disclosed. Nor is the record's interest in the excess.**
- Place: status paragraph, GLN1_note_body.tex line 23: "QAC1 also scored model bands; those labels compare models of
  the Galaxy and are not part of this note". Section 5 closing paragraph (line 78): "Why it matters to the record". README
  "Choices", first bullet.
- What is wrong:
  - QAC1's frozen labels compare form B, the project's own law of gravity, with LCDM's predicted halo. They read "Form B
    is EXCLUDED and LCDM's predicted halo is CONSISTENT, on both footings and at all four R0"
    (QAC1 RESULT.md lines 9-10; qac1_dr4.out "LABEL [canonical]" and "LABEL [alt]").
  - Calling these "models of the Galaxy" hides that one of them is a theory of gravity, and the author's own.
  - DR4MJ1's frozen criteria quote the reason the note itself gives ("the mapping ... is in doubt"). They also disclose:
    "this choice is made knowing that QAC1's lane word is halo-side, so dropping it moves the word's input toward form B"
    (DR4MJ1 FROZEN_CRITERIA.md lines 81-85). DR4MJ1 RESULT.md lines 25-26 add that the joint odds turn on whether the
    glide measures the axisymmetric radial force.
  - The note quotes the first half of that paragraph and leaves out the disclosure. The archive the note ships
    (qac1_dr4.out, DR4MJ1 RESULT.md) prints the labels anyway.
- Why it matters: a reader who later finds the labels will read the omission as self-serving. A note that quantifies an
  excess the author's programme uses to discount a measurement that went against its own law has a declared-interest
  problem.
- Correct statement (status paragraph, without grading anything): "QAC1's pre-registered labels, which are not re-graded
  here, read the project's own law (form B) EXCLUDED and LCDM's predicted halo CONSISTENT, on the assumption
  g_R = V_c^2/R0. The record's DR4MJ1 later left the glide out of its carrying joint because that assumption is in
  doubt, and said in its frozen criteria that this choice moves the word toward form B. The excess quantified here is
  therefore not neutral to the author's programme."

**2. The record's earlier estimate of the same self-built V_c(R0), 229.15 +- 9.80 km/s, is left out, and the README
misdescribes it as "from memory".**
- Place: README "Choices" bullet 2 ("the 'DR4 self-built 229.2 +- 9.8' are from memory and are not used") and "Where the
  source files read differently" item 1. The note says nothing about it. The headline range "3.6 to 11.7 sigma"
  (summary, metadata) and Table 1 rows 1 and 4 depend on it.
- Evidence:
  - The value is not from memory. qac1_redteam_vc.py line 22 reads it from "DR4MWV1 BLIND_RERUN.md (MWB1 detail)", and
    BLIND_RERUN.md line 47 prints "V_c(R0) 229.15 +- 9.80".
  - With it, QAC1's red team gives 3.2 sigma (measurement only) and 2.7 sigma (with the floor) for row 1's comparison
    (qac1_redteam_vc.out line 3).
  - QAC1 RESULT.md, at the pin, sums the red team as "2.7-3.9 sigma with the 4 % floor included".
  - QAC3 READ.md's table repeats 3.17 / 2.76 sigma for the Collaboration's value.
  - MWD1's later 3.44 km/s systematic is a different construction: six bracket half-ranges, with v_y only +-3 km/s
    (mwd1_vc_r0_info.py docstring; DEPARTURES D4). It gives M 6.9 and F 4.3.
  - [reviewer] With 229.15 +- 9.80: V_c^2/R0 = 2.081 +- 0.178, difference +0.588, M 3.16 sigma, F 2.74 sigma.
- Correct statement: print both record estimates of the self-built V_c(R0) and their sigma, or give a reason, from a
  lane file, why MWD1's error replaces MWB1's. Correct the README. Change the summary's lower end, or say that the record
  itself has printed 2.7 sigma for this comparison.

**3. No error treatment carries a term for large-scale astrometric systematics in the quasar proper motions, though
the note's own sources put that term at the size of the excess. The summary and metadata still lead with "3.6 to 11.7
sigma".**
- Place: section 3 "Error treatments" (line 38); Table 1; summary line 25 ("from 3.6 to 11.7 sigma"); metadata
  description.
- What is wrong:
  - S, M and F contain the glide's formal error, the l_max term and the magnitude term. F adds a model floor, which QAC1
    defines as a model-side term for the Sun's peculiar acceleration (QAC1 FROZEN_CRITERIA section 4).
  - None of them contains a frame-level systematic of the glide itself.
  - The sources say that term is large:
    - The Collaboration's EDR3-to-DR4 change of 0.78 uas/yr is attributed to "unaccounted systematics in the astrometry
      affecting the glide, its uncertainty, or both" (QAC3 section 5). [reviewer] 0.78 uas/yr = 0.36e-10 m/s^2, 79 % of
      the 0.457 excess over the printed expectation.
    - On the same sources DR4 minus DR3 is +0.286, 50 % of row 1's difference (QAC2).
    - QAC2's caveats say its sign-flip mocks remove small-scale correlated errors, "so the mock sds could be slightly
      low".
    - QAC4 B.12 (search excerpt only) has the DR4 astrometric paper quoting a 3.5 uas RMS residual at 5 deg smoothing.
  - The S column for row 1 (11.7) also drops MWD1's own systematic. That systematic is 0.063, 15 times MWD1's
    statistical error, and MWD1 says V_c(R0) "moves one-for-one with the adopted v_y".
  - Neither QAC1's frozen rule (sigma_total) nor its red team (measurement only; with floor) quotes a statistical-only
    sigma. S is the kit's own addition.
- Correct statement:
  - Say in section 3, in Table 1's caption and in the summary that no treatment includes a large-scale astrometric
    systematic of the glide. Say that the two release-to-release changes the sources report are 50 % to 80 % of the
    excess.
  - Take S out of the summary and metadata range (or label it "statistical only, which omits MWD1's systematic"), and
    quote the summary range from M and F.

**4. The summary and metadata turn QAC2's NO WORD into a finding: "Splits of the quasar sample show no part that carries
the excess".**
- Place: summary (line 25); metadata ("Splits of the quasar sample show no part that carries the excess, at low power").
  Reading (a), against column: "no powered split differs".
- Evidence:
  - QAC2's frozen word is NO WORD (three twins failed).
  - Only 4 of 17 comparisons have power. Those four are one ecliptic band, the brightest magnitude third and two
    proper-motion-error thirds (qac2_run.out), so no powered comparison is a sky-hemisphere or latitude split.
  - QAC2 states that "a systematic of about 0.5e-10 that lives in a part of the sky could hide in most splits".
  - "Nothing in the sample carries the excess selectively" appears in QAC2 only under its reading (i), one of two
    readings at equal strength.
- Correct statement: "No split differs by more than |z| = 1.84. Only 4 of 17 comparisons had power to see a 0.5e-10
  difference, and none of those divides the sky by latitude or hemisphere. QAC2's frozen word is NO WORD." In reading
  (a), say which kinds of split were powered.

### SHOULD FIX

**5. The two expectations are not on the same solar frame. The statement that a frame change "moves both together"
hides where most of the 5.7 % gap between them comes from.**
- Place: reading (c), "for" column (line 73); section 2 (ii).
- Evidence:
  - MWD1's frame has v_y,sun = 247.30 km/s at 8.178 kpc (mwd1_run.py line 167; SB1 sb1_curve.py VSUN, "Ou+24").
    [reviewer] v_y/R0 = 30.24 km/s/kpc, i.e. 6.379 mas/yr.
  - The printed expectation uses 6.411 mas/yr, so Theta0 + V_sun = 248.54 km/s (QAC4 B.6).
  - The two then differ in the Sun's peculiar azimuthal speed. The record's DR4 stars give v_y - V_c = +17.49 km/s; the
    printed value uses Schoenrich's 12.24 km/s.
  - [reviewer] 236.30 - 229.81 = 6.49 km/s = 1.24 (frame) + 5.25 (peculiar speed).
- Correct statement: print the two frames' v_y (or angular speeds) and the two peculiar speeds side by side. Say that the
  record's V_c(R0) sits below the printed one mainly because its DR4 stars give a solar peculiar speed 5.25 km/s larger
  than Schoenrich's, and that a common Sgr A* change would not move the two by the same amount.

**6. Prior work is described as stating an excess more often than its sources say, and the EDR3 paper's own agreement
statement is left out.**
- Place: summary ("VLBI papers note maser-based expectations below their values"); section 6, first paragraph.
- Evidence:
  - Only ICRF3 says the maser estimates "point to somewhat lower values" (QAC4 B.5).
  - MacMillan et al. 2019 describe 5.1-6.4 as near the maser 4.8-5.4 (QAC4 B.4), the opposite emphasis.
  - Titov & Krasna 2018 also give 5.1 uas/yr from Reid et al. 2009 values and a 4.3-5.7 range from de Grijs & Bono. QAC4
    says "the page did not show them flagging it as too high" (B.2). The note gives only "against an expected 3.8 from
    the IAU values", under the heading "The excess in words, before this note".
  - The EDR3 paper's printed verdict, "our estimate of the solar system acceleration agrees with the theoretical
    expectations from galactic dynamics" (QAC4 B.6; 7.33 +- 0.51 against 6.98 +- 0.12), is not mentioned. That is the
    most relevant prior statement for a reader.
  - Kouvelis et al. 2025 [11] is listed under "Further measurements", but QAC4 gives it no number, only a 2-3 sigma
    tension with a constant-in-redshift dipole. That bears directly on reading (a) (QAC4 A.11).
- Correct statement:
  - "ICRF3 notes maser-based values below its own; MacMillan et al. describe them as near."
  - Give Titov & Krasna's three expectations, without implying they flagged an excess.
  - Quote EDR3's agreement statement with its numbers.
  - Move Kouvelis et al. to reading (a) as a statement about the dipole's redshift dependence (PROVISIONAL).

**7. The printed expectation compared is the axisymmetric scalar (6.98), although the EDR3 paper also prints an
expected X component with every term included.**
- Place: Table 1 rows 2-3; summary range "20.6 to 28.1 %".
- Evidence: QAC4 B.6 and E: expected (X, Y, Z) from (+6.89, -0.20, -0.20) to (+7.17, -0.48, -0.40) km/s/Myr. Against
  that X range the Collaboration's a_X is +18.0 % to +22.8 % (QAC4 lane arithmetic). [reviewer] The record's g_R is
  +17.4 % to +22.2 %.
- Correct statement: g_R and a_X are X components, so the like-for-like printed expectation is the X range. Add it to
  Table 1 or to the per-cent range, or say why the scalar is used.

**8. The Collaboration's EDR3 statement is quoted in part.**
- Place: section 4 (line 57); reading (a), "for" column.
- Evidence: QAC3 section 5 also records that the authors "believe DR4 systematics are considerably smaller than EDR3's,
  so the DR4 uncertainties may be more realistic". Their conclusions attribute the difference "mainly to systematic
  errors in the EDR3 proper motions".
- Correct statement: add both clauses (PROVISIONAL). Reading (a) should not imply that the authors suspect DR4.

**9. The Collaboration's "Sect. 4 of" the EDR3 paper does not match where QAC4 read the expectation (EDR3 Sects.
3.1-3.5).**
- Place: section 6 quote; README item "the EDR3 paper's expected value (... Sect. 3)".
- Evidence: QAC4 B.10 quotes "Sect. 4 of" Gaia Collaboration et al. (2021). QAC4 B.6 read the expected value in "HTML
  Sects. 3.1-3.5".
- Correct statement: list this under "What a person must check". Either the arXiv and journal numbering differ or one
  summariser pass is wrong. The note's identification of the Collaboration's "expected" with 6.98 rests on it.

**10. Reference grouping and one label mislead.**
- Place: section 6, "the inputs of the expectations [17, 18, 21, 24, 14, 15]"; reference [15].
- Evidence:
  - [14] (a review), [15] (the DR4 astrometric-solution paper) and [21] (Eilers et al. 2019, a V_c measurement) are not
    inputs to either expectation. The printed one uses [16], [19] and [22]; the record's uses its own curve.
  - [15] carries QAC4's "NOT FOUND on the page (search excerpt only)". That label refers to one sentence. QAC3 read the
    paper's abstract and HTML in parts (QAC3 lines 14-16, 135-137), and README item 2 notes this, but the note prints the
    label bare.
- Correct statement: regroup the references as inputs, context and companion papers. Add to [15]: "QAC3 read the
  abstract and HTML in parts; the label refers to the 5 uas/yr sentence".

**11. A third DR4 measurement in the sources is printed but left out of the comparison, and it is not said that it is
an amplitude.**
- Place: section 6, Akhmetov et al. "2.577 +- 0.051"; summary "larger by 20.6 to 28.1 %".
- Evidence: QAC4 A.15 gives 2.577 +- 0.051 as the acceleration from the pixelised Galactic amplitude 5.595 +- 0.105
  uas/yr, a total, not the X component. QAC4's own arithmetic gives +16.6 %, 6.0 sigma against the printed expectation.
  [reviewer] +23.1 % against the record's 2.093. Their individual-source amplitudes are 5.776 / 5.737.
- Correct statement: say it is an amplitude. Either compare it alongside (PROVISIONAL) or say why it is left out, so
  that the summary's range is not read as covering every DR4 value in the files.

**12. "Fixed in the kit's criteria before this text" suggests pre-registration.**
- Place: section 3 (line 38).
- Evidence: GLN1 FROZEN_CRITERIA section 0: "The numbers the note will print were therefore seen before this file".
- Correct statement: "chosen in the kit's criteria after all the numbers had been seen".

**13. The contamination sentence generalises a three-population toy model.**
- Place: section 4 (line 58), "none can raise it".
- Evidence: QAC2 caveat: "The contamination model is a toy: three reflex populations, one distance law each, no
  intrinsic streaming".
- Correct statement: "each of the three toy reflex populations lowers g_R; the model has no intrinsic streaming".

**14. The audit has a single extraction route for every value read from a markdown file and for several json keys. A
wrong field there passes all 16 checks.**
- Place: GLN1_audit.py A2 (re-runs GLN1_sources.py itself), A12 (`json_route`, covering only q1, q2 and mw
  V_c / g keys).
- Blind spot:
  - Values read from QAC3, QAC4 and MWD1 RESULT.md are extracted only by GLN1_sources.py's regexes.
  - mw.syst.vy, mw.*.vy and mw.*.vyd come from json but are not in A12's key map.
  - A5, A6, A7 and A11 all start from the facts, so they inherit any wrong read.
- Planted errors that would pass:
  - In GLN1_sources.py line 262, read `syst_halves["hnu"]` instead of `["vy"]` for mw.syst.vy. The note would print "its
    bracket contributes 1.55 of the 3.44 km/s". Nothing else depends on it, no Lean theorem uses it, and A13 would
    accept 1.55 because it is then a needle.
  - Similarly, a regex that captured the (alpha, delta) row of QAC3's table for c3.l / c3.b would print (268.5, -32.2)
    as Galactic (l, b).
- Fix: an independent second route (a hand-written table of expected values with their source line numbers) for every
  markdown-read value and every json key not in A12. Add the hnu-for-vy plant as a twin.

**15. Two end-to-end refusal cases do not test what their labels say. The guards see only this process.**
- Place: GLN1_publish_refusal_test.out lines 10-11; GLN1_publish_refusal_test.py (OTHER).
- Evidence:
  - "a dated owner decision on another question (no decision line)" and "--check mode with that decision" are both
    refused with "the decision file is not in closure_2026_12_04/", because OTHER is in closure_2026_12_03/. The
    missing-line path is reached only through the fixture.
  - Sockets are patched in-process only. Git subprocesses and the Part 4 audit subprocess are not watched, which the
    output's own wording admits.
  - The token guard matches file names (".env", "token", "credential"). A token taken from an environment variable
    would not be seen.
- Fix: use a dated decision file on another question inside closure_2026_12_04/ (or a fixture written to a temporary
  copy) so that the case reaches the line check. State the in-process scope of the guards in the README.

**16. Reading (c)'s Julian-year item has no size.**
- Place: reading (c), "for" column (line 73).
- Evidence: [reviewer] the difference between a Julian and any other year convention is about 2e-5 relative, against a
  20-28 % excess.
- Correct statement: give the size, or drop the item. Finding 5 supplies a real frame difference for this column.

**17. "g_R moves by up to 0.11 with fit degree" in reading (a) uses l_max = 1.**
- Place: reading (a), "for" column.
- Evidence: qac1_dr4.out: l_max 2-8 lie within 0.024 of l_max 3. The 0.11 is the l_max = 1 fit (2.770), which has no
  higher harmonics. QAC1 froze sigma_lmax over 4-8 only.
- Correct statement: "by 0.10 at l_max = 1 and at most 0.024 for l_max 2 to 8".

### OPTIONAL

**18. Non-radial components.** g_phi = -0.181 +- 0.047 and a_z = -0.141 +- 0.058 are printed but not set beside the EDR3
expected Y and Z ranges (QAC4 B.6: Y -0.20 to -0.48, Z -0.20 to -0.40 km/s/Myr; [reviewer] -0.063 to -0.152 and -0.063
to -0.127e-10). The sign conventions must be checked first. If they hold, the non-radial components sit near the printed
expectation while the radial one does not. That is informative for reading (a).

**19. Context for V_c values.** Bovy's 244 +- 8 km/s is at R0 = 8.275 kpc (QAC4 B.7). The four "recent values"
(229.63-236.8) have no stated R0 (QAC4 C), and Reid et al. 2019 is at R0 = 8.15. Say so where they are compared with a
V_c at 8.178.

**20. Share of the excess.** "50 % of the excess" uses the full-sample g_R. On the same sources DR4 alone is 2.701, so
[reviewer] the share is 47 % against the record and 63 % against the printed expectation. Name which excess. Also worth
one line: DR3 alone on the same sources is 2.420 +- 0.149, [reviewer] +9.4 % and 1.4 sigma above the printed
expectation.

**21. Selection wording.** "Gaia-CRF4 sources with five- or six-parameter solutions": QAC3 reads CRF4 as six-parameter
only, while QAC1's red team found 2,838 five-parameter rows. The 4-row difference (2,827,692 against 2,827,696; README
item 3) is harmless to the note, which does not print the row count. One sentence would pre-empt the question.

**22. Wording of quoted texts.** "QAC4 records No number for the expectation, ..." (capital N mid-sentence) and "QAC4
found no explanation in print (Any explanation of the excess: none was found ...)" read as pasted fragments. Also, "in
print" overstates one summariser look-up made the day after release. Say "in the pages QAC4 read".

**23. Lean theorem names.** `every_contamination_population_lowers_the_glide` certifies that six numbers are negative,
not a physical statement. Neutral names (for example `contamination_shifts_negative`) avoid a reader taking the
certificate as a physics claim.

**24. MWD1's own verdict.** MWD1's lane result is NO VERDICT (DISTANCE SCALE). Near R0 its distance bracket is only 0.39
km/s, so the V_c(R0) row is little affected. One clause saying so would answer the obvious question.

**25. "Public" means the local origin/main ref.** A3 and the publish gate trust the local remote-tracking ref. A
`git fetch` immediately before the audit run that precedes publication, recorded in the output, would make "public"
literal.

**26. Two commits for one file.** The lanes table cites QAC1's result as 42c023a3c1. The manifest cites the same RESULT.md
at d0c6e2e6b4 (both public). At the pin, RESULT.md carries a post hoc red-team section that 42c023a3c1 lacks. Cite the
commit whose blob was read, or both.

**27. "The record".** The note uses "the record" throughout as a noun for the project's research record without
defining it. The criteria (section 3, "Every term an outside reader meets is defined") ask for a definition.

## Checked and found correct

- Table 1, every cell [reviewer]:

  | Row | Difference | Per cent | sigma | Combined error |
  |---|---|---|---|---|
  | 1 | +0.5756 | +27.50 % | S 11.71, M 6.92, F 4.25 | S 0.0491, M 0.0831, F 0.1353 |
  | 2 | +0.4567 | +20.65 % | M 6.87, F 3.63 | |
  | 3 | +1.48 | +21.20 % | M 6.35, F 3.60 | |
  | 4 | +0.5879 | +28.09 % | M 6.59, F 4.21 | |

- R0 rows: +28.4 % (M 7.11) and +25.9 % (M 6.61).
- Conversions: 8.46 and 0.20 km/s/Myr = 2.6808 and 0.0634e-10; 6.98 km/s/Myr = 2.2118e-10; 4.80 uas/yr.
- Speeds and ratios: glide V_c 259.50 km/s; 29.7 and 23.2 km/s; 29.7 / 3.44 = 8.63; the Collaboration minus the record
  +0.012 (amplitudes +0.015); implied printed V_c 236.30 km/s.
- QAC1's budget, ladder, magnitude halves, |b| > 30 value, direction and counts all equal qac1_dr4.out and RESULT.md.
- QAC2's 17 comparisons and 4 powered, largest |z| 1.84 (power 0.01), the powered ones within 1.51, path 2 (-0.101
  against -0.138, AGREE), the paired test (+0.286, sd 0.148, z 1.93, power 0.65), each release alone, and the
  contamination range all equal qac2_run.out.
- MWD1's V_c(R0) rows, errors, v_y, v_y - V_c and the 2.75 v_y half-range equal vc_r0_info.out.
- QAC2's NO WORD, its split and release words, and the J word are printed verbatim and first.
- PROVISIONAL travels with every web-derived number I checked.
- The comparison uses the X component, not the amplitude.
- Every QAC4 per-entry row is cited, with QAC4's own label.
- No forbidden verb appears in the note's prose.
- The pin 38e43279fa and all ten commits in the lanes table are ancestors of origin/main and touch the files named. The
  lane folders are unchanged since the pin.
- The publish gate: a dated OWNER_DECISION file in closure_2026_12_04/, committed alone, in a commit that descends from
  the kit's last commit, carrying the exact line once and no negation. It is checked before any helper import or token
  read, and the build-md5, audit and committed-at-HEAD gates follow. I found no path to the network that avoids the
  decision gate.

## Not checked

- Anything against the source papers (no web; every QAC3 and QAC4 statement stays PROVISIONAL).
- The PDF's rendering, beyond the TeX.
- The Gaia acknowledgement character by character (left to A16).
- A Lean compile (not run).
- The archive's bytes against the manifest (not re-hashed).
- Whether the decision-gate history checks behave correctly on merge commits.
- Whether the 3.44 km/s or the 9.80 km/s error is the better estimate for the self-built V_c(R0). That is a question for
  the MWD1 and MWB1 owners (finding 2).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
