# HSG2 frozen criteria: an independent, hostile review of HSG1 (hosted systems under the PROPOSED frame convention)

2026-12-05. Written and committed alone, before any script or number of this lane. **POST HOC and information only:
this lane changes no row word, no gate word, adopts nothing, and the frame convention stays PROPOSED.** kappa = 1/2 and
5.41 FITTED. Footings never pooled (canonical a0 = 9.3603e-11, alt 1.1312e-10 m/s^2). Rule 6 and P9 stay ADOPTED. Cold
dark energy is a gravitating field component, never a particle.

Under review: `closure_2026_12_04/HSG1_hosted_systems_under_frame_convention/` (criteria a686801027, result 9a898a0b44).
Before freezing I read HSG1's FROZEN_CRITERIA.md, RESULT.md, INVENTORY.md and DEPARTURES.md, KFR2 REVIEW.md sections 3-5,
RB2 RESULT.md and the structure (keys, not results) of rb2.json, xf1.json, X1's per-system CSV, RGK1's layout grid and
CFG393's match table. Disclosure: HSG1's RESULT prints its numbers, and RB2 / XF1 print the record's static and moving
class statistics; I have seen those. I have NOT opened hsg1.py, hsg1.out, hsg1.json or the twins' outputs, and will not
until my own numbers are committed (then only to locate a difference). No script of HSG1 is imported or run.

## 1. HSG1's headline claims, verbatim (RESULT.md line numbers), each with my route and word rule

Words: **STANDS**, **STANDS WITH LIMITS** (holds, but only under a stated choice, reading or range), **DOES NOT STAND**.

| # | claim (verbatim, `RESULT.md:line`) | independent route | STANDS / WITH LIMITS / DOES NOT STAND |
|---|---|---|---|
| C1 | `:1` "no hosted row's word would change under the PROPOSED frame convention at the primary settings"; `:12` "Canonical: none at the primary settings."; `:18` "Alt: none, in any cell." | my own table of every hosted row (HSG1's list plus every miss found under item 1 below), graded at HSG1's frozen primary settings (JDB1 / RGK1 R_3, the frozen Jacobi test A, P9, speeds 50-300 km/s) and under each interpretation listed in section 3 | STANDS if no row (HSG1's or missed) changes word at primary settings under the interpretation HSG1 used; WITH LIMITS if HSG1's rows hold but a missed row, or another reasonable interpretation of the text (section 3), changes a word; DOES NOT STAND if a row HSG1 graded changes word at its own primary settings in my computation |
| C2 | `:13-16` "scorecard row 37 ... PASSES -> FAILS if the Milky Way's R_3 is RGD1's 123.9 kpc instead of JDB1's 99.49 kpc" ... "+1.107 [+0.001, +1.759], B FAILS HIGH by 0.001 dex at the lower end. At 99.49 kpc it reads +0.682 [-0.012, +1.759], B CONSISTENT" | R_3 from RGK1's committed grid by my own interpolation; host R_3 from M_b = V_c^4 / (G a0) in SI; my own moving set (test B, my own Jacobi radii); the record's class statistic (RB2 `rb2.py:158-163`, reimplemented, seed 11, 4000 draws) with per-row uncertainty (i) as RB2's class_stat uses it (the row's MC sd) and (ii) as HSG1 FROZEN section 5 states it (hypot(sdMC, 0.15)); a seed scan (200 seeds) of the lower end | STANDS if my medians agree to 0.01 dex and both words (FAILS at 123.9, PASSES at 99.49) reproduce under (i) and (ii) and the lower end keeps its sign in >= 95 % of seeds; WITH LIMITS if the words reproduce at seed 11 under the convention HSG1 froze but flip with the per-row uncertainty convention or in > 5 % of seeds; DOES NOT STAND if the words do not reproduce at seed 11 under HSG1's frozen convention, or R_3 is off by > 1 % |
| C3 | `:18-19` "The MW classical class reads +0.661 [-0.048, +1.760] (R_3 99.45) and +1.098 [-0.033, +1.760] (R_3 116.2), B CONSISTENT." | as C2, alt footing | as C2 |
| C4 | `:21-22` "Under KFR2's recommended text (reading K) nothing is graded for satellite galaxies, by its own NOT GRADED clause." | reading of `closure_2026_12_04/KFR2_khronon_frame_independent_review/REVIEW.md:185-196` word by word (section 3) | STANDS if the text, read literally, places every satellite galaxy HSG1 graded in its NOT GRADED clause and no other; WITH LIMITS if the text's terms ("no R_3 of its own", "extended halo", "inside a host's R_3") admit a reasonable reading that grades some of them; DOES NOT STAND if the literal text grades them |
| C5 | `:26-30` "It damages rows that already fail ... MW ultra-faints: +0.634 -> +1.138 (test A) / +1.709 (test B), canonical; +0.592 -> +1.000 / +1.718, alt. Bright M31 dwarfs: +0.273 -> +0.387 / +0.828, canonical; +0.231 -> +0.343 / +0.636, alt." | my own moving sets and class statistics (route of C2) | STANDS if every number within 0.03 dex and every label equal; WITH LIMITS if labels equal but a number differs by more; DOES NOT STAND if a label differs |
| C6 | `:33-41` DF2 "goes to its Newtonian residual, +0.128 dex"; NGC 147 "-0.170 +- 0.161, not LOW, at any speed above 67 km/s"; DF4 "projected 165.3 > 113.9 kpc ... stays LOW"; "Row 36 stays FAILS on both footings because of IC 1613 alone" | rb2.json `E_N`, `e_N`; X1's Newton row for NGC 147; my R_3 for NGC 1052 and M31; R_A in SI | STANDS if numbers within 0.01 dex and 5 km/s and the row word equal; WITH LIMITS if the word holds but a number or the R_3 comparison differs; DOES NOT STAND if the row word differs |
| C7 | `:42-46` "G6 keeps PASSES, but its deciding number goes ... Pal 4 (104.05 kpc) lies outside the MW's R_3 at 99.5 kpc and inside at 124 / 116" | my R_3 values against Pal 4's R_GC as the record states it; R_A in SI for the three outer globulars from the record's masses | STANDS if both statements reproduce; WITH LIMITS if one needs a qualifier; DOES NOT STAND otherwise |
| C8 | table `:65-66` "G10a / G10c / G10d \| NOT EVALUABLE (the record holds no host list)"; "G11a / G11b \| NOT EVALUABLE" | search of the record for a host list (group catalogue matches, named hosts) | STANDS if no host list for those rows is on disk; DOES NOT STAND if one is, and then the row is graded here |
| C9 | INVENTORY.md:38-39 "No other hosted row was found" | search under item 1 (section 2) | STANDS if no miss; WITH LIMITS if misses exist and none changes a word under any reading HSG1 graded; DOES NOT STAND if a missed row changes word under reading L or K |
| C10 | `:114-118` "The own-R_3 test is bistable for an extended body ... Both states are self-consistent under the convention, so the convention does not decide which one a satellite is in." | both Jacobi tests computed by me; analysis of whether rule 6 (FORM6 `FORM_B_SIX_RULES.md:28-31`) or KFR2's text contains the test, or the test was supplied by the lane | STANDS if both states are self-consistent in my numbers and neither rule 6 nor the text supplies a criterion that picks one; WITH LIMITS if both are self-consistent but the two-valuedness comes from the operational test chosen (JDB1's present-day R_3 against r_J), and a different reasonable definition is single-valued; DOES NOT STAND if one of the two states is not self-consistent |
| C11 | `:125-128` "the convention adds an R_3 and R_A bookkeeping to a reading the record has carried since 11-08; it does not introduce a new physical claim about satellites" | compare the convention's reach (my table) with XF1's scope (`closure_2026_11_08/XF1_moving_host_field/RESULT.md`) | STANDS if every satellite consequence was already graded by XF1 / RB2's moving column; WITH LIMITS if most were; DOES NOT STAND if the convention reaches a row XF1 never graded and changes a word there |
| C12 | `:3`, `:50-51` the "primary settings" and the tests A / B | `git log -p` of HSG1's folder: what the criteria commit froze against what the result uses (item 4) | STANDS if every setting that decides a headline word was frozen in a686801027; WITH LIMITS if a headline rests on a post hoc departure that is labelled as such; DOES NOT STAND if an unlabelled post-result choice decides a headline word |

## 2. Items covered beyond the claims

1. **Inventory completeness.** Search: the current scorecard (`closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md`,
   45 rows, words placed 2026-11-29, the row list PAPER72 v1.8 describes); the gate table
   (`closure_2026_12_03/ARA3_action_search_all_gates/formB_full_gates/TABLE.md`) and the ledgers of
   `closure_2026_12_04/GTL3_every_passing_row_in_lean/` and `GTL4_every_failing_row_in_lean/` for G10, G11, G13; wide-binary,
   globular, Oort-cloud and cluster-member lanes of 2026-12-01 to 12-04. Every miss is listed with what the convention
   would do to it under readings K and L.
2. **The Milky Way's R_3 and row 37's margin** from first inputs, each footing separately, under the present convention
   (the record's static values, RB2 / RGD1) and the proposed one (K and L, tests A and B, R_3 99.5 and the V_c bracket).
   R_3's first input is RGK1's committed grid (`closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout.npz`,
   variant c, z 0); I do not re-derive FLD1's shell construction (stated as not checked). Host masses in SI.
3. **The two self-consistent answers** (C10).
4. **Post hoc choices** (C12).
5. **The text against the implementation** (section 3).
6. **Passing rows that could fail**, searched as hard as rescues of failing rows: G1, G3, G6, G10a, G11c, G12 and
   scorecard rows 1, 30, 34, 37; in particular the SPARC galaxies that are group satellites, if the record identifies them.

## 3. Interpretation points of KFR2 REVIEW.md:185-196 to be listed and each graded both ways

At least: (a) what test decides "no R_3 of its own"; (b) what "extended halo" means (a galaxy's cold component; or the
law's halo, which under rule 6 exists only inside an own R_3, making the clause circular); (c) hosts with no R_3 (hot
hosts, Coma): untouched, or the falling-clock sentence of the same text applies (as XF1 already graded Coma UDGs); (d) what
row word a NOT GRADED case leaves (the record's word kept, or the word marked as resting on an ungraded case); (e) the
body's size against R_A; (f) the speed (bracket, or the host's dispersion); (g) projected distances. For each, my table
prints the word under HSG1's choice and under the other reasonable choice.

## 4. Grading rules (mine, fixed now)

- **Moving** (a body loses its static boost beyond R_A): inside a slow host's R_3, no R_3 of its own (by the test named),
  and size beyond R_A = 2 G M_b / w^2 at the speed considered; at P9 (dust branch). Then the value is Newton on its baryons
  (X1's `Delta[Newton]`, rb2.json `E_N`), otherwise the record's form-B value (rb2.json "prim").
- Class statistic and label: RB2's rule (`rb2.py:158-163`, `:470-473`). Row 37 PASSES iff each graded class is
  B CONSISTENT; a class NOT GRADED by the convention keeps the record's label and is marked so.
- Test A: RB2's primary Jacobi radius (rb2.json `rJ_over_r12.prim` x r_1/2). Test B: baryons only,
  r_J = d (G M_b / (2 V_h^2 d))^(1/3), V_h 200 (MW) / 230 (M31) km/s (RB2's host speeds). Own R_3 iff R_3(M_b) < r_J.
  R_3 below the grid's lowest mass (log M_b 7) by my own power-law fit to the grid, labelled EXTRAPOLATED.
- SPARC satellites (if found): host = the group's brightest member (catalogue PGC1); projected distance from the two
  catalogue positions at the group distance; host baryons bracketed (a) the central's K-band light at M/L 0.6 and (b) the
  group's luminosity mass / 6.41 (both LABELLED ASSUMPTIONS); satellite M_b = 0.5 L[3.6] + 1.33 M_HI; speed w = sqrt(3)
  sigma_V of the group and the 50-300 km/s bracket; size = the last rotation-curve radius. G10a's line is "rms <= law +
  0.010" (`closure_2026_11_09/PD1_phantom_is_dust/FROZEN_CRITERIA.md:41`); I grade the rms increase with my own
  approximate grader (per point, g_bar < 10^-10.5, Upsilon 0.5 / 0.7, the law's nu), stated as an approximation of PD1's.
- Twins: T1 a planted wrong Milky Way R_3 (half and double), T2 a planted wrong host speed (w = 5 km/s), each must change
  at least one word in my table, or is reported NOT BITING.
- Known answers before anything is changed (must pass, else no word of mine is printed): KA1 MW R_3 99.49 / 99.45 kpc
  (JDB1 `jdb1.out`) to 0.5 %; KA2 RGD1's host R_3 123.9 / 116.2 (MW), 149.4 / 140.1 (M31), 113.9 / 113.8 (NGC 1052) to 1 %;
  KA3 RB2's class medians and intervals (MW classical +0.281 [-0.015, +0.573] / +0.241 [-0.052, +0.536]; bright M31 +0.273 /
  +0.231; ultra-faint +0.634 / +0.592) to 0.002 dex; KA4 XF1's moving MW classical +1.208 / +1.203 to 0.002 dex.

## 5. Discipline

One process, `nice -n 17 python3 -I -B`, light. No network. Writes only in this folder. Departures append-only in
DEPARTURES.md, each committed alone before use. REVIEW.md: per-claim words; one table of every hosted row (present /
proposed, each footing, never pooled); "What the owner should know before deciding" (at most 10 sentences); corrected
text for any claim that does not stand; what I could not check.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
