# HSG2 REVIEW: an independent, hostile review of HSG1 (hosted systems under the PROPOSED frame convention)

2026-12-05. **POST HOC and information only: this lane changes no row word and no gate word, adopts nothing, and the
frame convention stays PROPOSED.** kappa = 1/2 and 5.41 FITTED. Footings never pooled (canonical a0 = 9.3603e-11, alt
1.1312e-10 m/s^2). Rule 6 and P9 stay ADOPTED. Cold dark energy is a gravitating field component, never a particle.

Criteria `FROZEN_CRITERIA.md` (5ca7dc1868, committed alone first); departure D1 (c85bf75cc2, committed alone before use);
script, known answers and twins `hsg2.py` -> `hsg2.out` / `hsg2.json`, `hsg2_TWIN_T1h.*`, `hsg2_TWIN_T1d.*`,
`hsg2_TWIN_T2.*` (7a04c2576e), committed before I opened HSG1's script. Under review:
`closure_2026_12_04/HSG1_hosted_systems_under_frame_convention/` (criteria a686801027, everything else 9a898a0b44).
One process, about 1 minute per run (most of it the seed scan).

## Words per claim

| # | HSG1 claim (`RESULT.md` line) | word | why |
|---|---|---|---|
| C1 | `:1`, `:12`, `:18` no hosted row's word changes at the primary settings | **STANDS WITH LIMITS** | True for every row HSG1 graded (reproduced). Not true for a row it called NOT EVALUABLE: G10a's SPARC group members (C8) change word under the literal reading in most cells, test A included. And under a second reasonable reading of the text (hot hosts, section 3 c) row 37 reads FAILS on both footings with test B. |
| C2 | `:13-16` row 37 canonical PASSES -> FAILS at R_3 123.9 kpc; +1.107 [+0.001, +1.759]; +0.682 [-0.012, +1.759] at 99.49 | **STANDS WITH LIMITS** | Every number reproduced to 0.001 dex. The FAILS word holds in 71.5 % of 200 bootstrap seeds (lower end mean +0.016, sd 0.027); the PASSES at 99.49 holds in 99.5 %. It needs test B (post hoc, D1) and an R_3 that belongs to 1.29e11 Msun of baryons, about twice the record's Milky Way (log M_b 10.825). |
| C3 | `:18-19` alt +0.661 [-0.048, +1.760] and +1.098 [-0.033, +1.760], B CONSISTENT | **STANDS WITH LIMITS** | Reproduced exactly; at 116.2 kpc the CONSISTENT word flips to FAILS HIGH in 17 % of seeds. |
| C4 | `:21-22` under KFR2's text nothing is graded for satellite galaxies | **STANDS WITH LIMITS** | True if "extended halo" means a galaxy's halo regardless of the rules. Under rule 6 a body with no R_3 of its own has no cold halo of its own, so "no R_3 of its own and no extended halo" collapses to "no R_3 of its own", which is HSG1's reading L (section 3 b). |
| C5 | `:26-30` failing dwarf classes fail by more | **STANDS** | +1.138 / +1.709, +1.000 / +1.718, +0.387 / +0.828, +0.343 / +0.636 reproduced exactly; labels B FAILS HIGH unchanged. |
| C6 | `:33-41` DF2 +0.128, NGC 147 -0.170 +- 0.161 above 67 km/s, DF4 outside 113.9, row 36 FAILS | **STANDS** | DF2 +0.128 +- 0.317, NGC 147 -0.170 +- 0.161 with R_A = r_1/2 at 66.7 km/s, DF4 165.3 > 113.9 / 113.8. DF2 is "inside" only on its projected distance (a lower bound), so its rescue is an upper bound. |
| C7 | `:42-46` G6 keeps PASSES; Pal 4 out at 99.5, in at 124 / 116 | **STANDS** | Pal 4 R_GC 104.05 against 99.49 / 99.45 and 123.9 / 116.2; R_A 0.002-2.9 pc against r_h 16-28 pc. |
| C8 | table `:65` G10a / G10c / G10d NOT EVALUABLE, "the record holds no host list" | **DOES NOT STAND** (for G10a) | The record holds one: `campaign_fresh_gravity/CFG393_group_catalogue_rar/cfg393_match_table.csv` matches SPARC to Kourkchi-Tully 2017 groups (45 KT2017 members that are not their group's brightest; CFG393 counts 26 satellites of log M_h >= 12.5 groups, `cfg393_group_rar_results.json`). Graded below. For G10c (field LSB discs, HUDs) and G10d (7 Humphrey ellipticals, NGC 4472 and 4649 in the hot Virgo cluster) no host list is on disk: those stand. |
| C9 | INVENTORY.md:38-39 "No other hosted row was found" | **DOES NOT STAND** | Missed: G10a's SPARC group members (word changes under reading L); GFC1 / GFC2 globular field contrast (27 Galactic globulars); OORT1 / OORT4 (the Sun's Oort cloud); scorecard rows 11-13 and 39-41 (lens samples with satellites); row 31 (tracers). Only the first changes a word (table). |
| C10 | `:114-118` the own-R_3 test is bistable | **STANDS WITH LIMITS** | Both fixed points are self-consistent in my numbers (6 / 8 MW classical canonical have an own R_3 with their law halo, 0 / 8 without). But the two-valuedness is made by the operational test (JDB1's present-day R_3 against r_J, `JDB1 RESULT.md:75-77`), not by rule 6 (`FORM_B_SIX_RULES.md:28-31`, no tidal clause) or by KFR2's text (no test at all). A history definition is single-valued. And the record's adopted re-grade RGD1 already gives each dwarf its own R_3 (`RGD1 RESULT.md:32-36`), i.e. the record sits in the test-A state. |
| C11 | `:125-128` the convention "does not introduce a new physical claim about satellites" | **DOES NOT STAND** | Under reading L it reaches SPARC group members, which XF1 never graded, and changes G10a's word there; XF1 moved only Coma UDGs and MW classical dwarfs. |
| C12 | `:3`, `:50-51` primary settings frozen | **STANDS WITH LIMITS** | R_3 values, speed bracket, test A, P9 and the FRAGILE rule were in a686801027. Test B, on which the only FRAGILE headline rests, was added after the first run (D1, labelled) and committed together with the results, not alone before use. Its section 5 states hypot(sdMC, 0.15) for moved rows; the class statistic it printed uses sdMC alone (`hsg1.py:268`); no word moves either way (my table: both). |

## Known answers and twins (all pass or bite)

- KA1: MW R_3 at log M_b 10.825 from RGK1's grid by my interpolation: 99.49 / 99.45 kpc; my fit to the grid
  -1.6360 / -1.6353 + 0.3356 log M_b (JDB1's). KA2: host masses V^4 / (G a0) in SI: MW at 200 km/s 1.288e11 / 1.066e11
  Msun -> 123.9 / 116.2 kpc; M31 at 230 -> 149.4 / 140.1; NGC 1052 at 1e11 -> 113.9 / 113.8 (RGD1's). KA3: RB2's three
  graded class statistics, exactly. KA4: XF1's moving column +1.208 / +1.203 and +1.555.
- T1h (MW R_3 halved): no MW classical dwarf is inside; row 37's canonical FAILS cell returns to PASSES. T1d (doubled):
  six MW classical dwarfs move under test B and every test-B cell on both footings reads B FAILS HIGH. T2 (w = 5 km/s):
  R_A grows 1e4-fold; the canonical FAILS cell returns to PASSES and every failing SPARC cell returns to PASSES.

## The table: every hosted row, present convention and proposed one, per footing (never pooled)

"L-A" / "L-B" = HSG1's literal reading with the frozen Jacobi test (law halo) / the baryons-only test. "K" = KFR2's text
as HSG1 read it. Speeds 50-300 km/s unless stated; P9 (every body on the dust branch).

| row | objects | present (can. / alt) | proposed, canonical | proposed, alt |
|---|---|---|---|---|
| G1, G3, row 2 | the Sun, planets | PASSES / PASSES | PASSES (K, L): R_A 0.029-0.034 AU < Mars; deciding numbers become MS3's moving brackets (KFR2) | same |
| G2, row 38, G15 | wide binaries | FAILS / FAILS; UNDECIDED | unchanged (V3S-MOVE, gamma_r = 1, Newtonian like V3S-REST) | same |
| G6 | Pal 4, Pal 14, NGC 2419 | PASSES / PASSES | PASSES; the L* floor no longer follows; Pal 4 in or out with the MW R_3 | same |
| GFC1 / GFC2 (missed; not a gate) | 22-27 Galactic globulars | NEITHER / UNDECIDED | unchanged: the convention picks the MOVE (Newton) prediction those lanes already carry | same |
| OORT1 / OORT4 (missed) | the Sun's Oort cloud | NO POWER | unchanged: form B is Newtonian there at rest or moving | same |
| row 37 | MW classical (8) + Coma UDGs (9) | PASSES / PASSES | K: NOT GRADED BY THE CONVENTION (record's word kept, resting on a case the text leaves ungraded). L-A: PASSES (+0.404 [-0.012, +0.974]; Sculptor, Ursa Minor move). L-B: PASSES at 99.49 (+0.682 [-0.012, +1.759]); **FAILS at 123.9** (+1.107 [+0.001, +1.759]; 71.5 % of seeds). L-B with Coma's falling clock (section 3 c): **FAILS** (Coma +1.411 [+0.832, +2.009]) | K: NOT GRADED. L-A: PASSES (no member moves; Ursa Minor's own R_3 2.01 vs r_J 2.02 kpc, Sculptor 3.62 vs 3.68). L-B: PASSES (+0.661; +1.098 at 116.2, FAILS in 17 % of seeds). L-B with Coma's falling clock: **FAILS** (+1.409 [+0.806, +2.007]) |
| row 35 | MW ultra-faints (31), bright M31 (25) | NO POWER (scorecard); RB2 B FAILS HIGH / B FAILS HIGH | K: NOT GRADED. L: B FAILS HIGH, larger (+1.138 / +1.709; +0.387 / +0.828; at 123.9 L-B ultra-faints +1.978) | L: +1.000 / +1.718; +0.343 / +0.636 |
| row 36 / R36 | DF2, DF4, NGC 147, IC 1613 | FAILS / FAILS | K: NOT GRADED. L: FAILS (IC 1613 no host; DF4 outside NGC 1052's R_3); DF2 +0.128 and NGC 147 (w > 66.7 km/s) no longer LOW | same |
| row 34 | LMC reflex | EQUALS THE LAW (RFX1 FRAGILE) | not recomputed here (HSG1: R1 reading, FRAGILE) | same |
| **G10a, row 1** | SPARC galaxies in KT2017 groups (45 members) | **PASSES / PASSES** | K: NOT GRADED (satellite galaxies). L-A: **FRAGILE**: host baryons (a) (central's K light x 0.6): 1-3 move, rms rise +0.001-0.006 on my grader (PASSES), +0.002-0.019 on PD1's base (FAILS at w = sqrt(3) sigma_V and 300); host baryons (b) (group mass / 6.41): 12 move at sqrt(3) sigma_V and at 300, rise +0.020 / +0.021 (**FAILS**), 3 at 50 km/s (PASSES on mine, FAILS on PD1's base). L-B with (b): 6-16 move, rise +0.013-0.040, **FAILS** at every speed | K: NOT GRADED. L-A: (a) as canonical; (b) 13 move, rise +0.025 / +0.026 (**FAILS**), 4 at 50 (PASSES on mine, FAILS on PD1's base). L-B with (b): **FAILS** at every speed |
| G10c, G10d | field LSB discs and HUDs; 7 X-ray ellipticals (2 in Virgo, a hot host) | FAILS / FAILS | NOT EVALUABLE (no host list); the Virgo pair would be NOT GRADED (hot host) | same |
| G11a, G11b; rows 11-13, 39-41 | KiDS / Euclid lenses (satellite shares) | G11a FAILS, G11b NOT DECIDED; rows as placed | NOT EVALUABLE here (satellite share per stack not checked) | same |
| G11c | isolated lenses | PASSES / PASSES | unchanged (no host by selection) | same |
| G13, RB1, row 19 | cluster members, the Bullet | FAILS / FAILS (G13a) | NOT GRADED under HSG1's reading of hot hosts; not computed under the falling-clock reading | same |
| G9, G12; rows 27, 28, 30, 31 | preferred frame; the host itself; tracers | PASSES; rows as placed | NO STATIC BOOST USED | same |

The moved SPARC members' Newtonian residuals beyond R_A are +0.17 to +0.98 dex (median over their outer points), e.g.
IC 2574 +0.61, NGC 5033 +0.56, UGC 07399 +0.92 (hsg2.out). The record measures these galaxies on the law: CFG393's
satellites sit +0.032 +- 0.027 dex from the field galaxies on the RAR (`CFG393 README.md`).

## Section 3: where HSG1 had to interpret KFR2 REVIEW.md:185-196, and what the other choice gives

| point | the text | HSG1's choice | another reasonable choice | what changes |
|---|---|---|---|---|
| a | "no R_3 of its own": no test given | JDB1's R_3(M_b) < r_J; test A frozen, test B post hoc | the satellite's third caustic formed before infall (history; not computable from the record); or own R_3 against r_1/2 (RGD1's quantity, in which every graded dwarf has one) | A vs B moves 2 vs 4 MW classical (canonical), 0 vs 4 (alt); the record's RGD1 state is test A's |
| b | "no extended halo" | every galaxy has one (reading K); L ignores it | under rule 6 a body without an own R_3 has no cold halo of its own, so the clause reduces to (a) | K -> L for every satellite galaxy |
| c | moving clause only "inside a host's R_3"; same text: "Where the clock falls freely it moves with the local linear bulk flow" | hot host (Coma): untouched, NOT GRADED | Coma's clock falls and moves with the cluster's mean flow; UDGs move through it at about 1000 km/s (XF1 already graded this state, `XF1 RESULT.md:1`) | test B: all 9 UDGs move (test A: 1 / 9); Coma B FAILS HIGH on both footings, so row 37 FAILS on both footings, independent of the MW R_3 |
| d | NOT GRADED clause | the row reads NOT GRADED BY THE CONVENTION | the record's word stays but is marked as resting on a case the convention does not decide | row 37's PASSES would carry that mark under K |
| e | "beyond its accretion radius" | size = r_1/2 (dwarfs), r_h, Mars's orbit | the outermost measured radius | no dwarf word moves at P9 (R_A << r_1/2); for SPARC it decides which outer points go Newtonian |
| f | "at its velocity relative to the host" | 50-300 km/s bracket | sqrt(3) sigma_V of the group | SPARC: 1-4 vs 12-16 movers |
| g | "inside a host's R_3" | projected distances for DF2, DF4 | 3D distance (unknown) | DF2's rescue and the SPARC movers are upper bounds |
| h | host of a diffuse group | n/a | the brightest member (my choice) | the SPARC result depends on it and on the host's baryons (a) vs (b) |
| i | "at linear order" | P9 dust branch | mu_K = 0 (transonic cells, HSG1 D2) | not regraded here |

## What the owner should know before deciding

1. HSG1's arithmetic is right: I reproduced every dwarf number it prints, to 0.001 dex, from my own code.
2. Its headline "no word changes" holds for the rows it graded, but it missed the one place where a PASSING gate is reached: the 45 SPARC galaxies the record itself places in groups.
3. Under the literal reading, those group members lose their boost, and G10a's rotation-curve gate fails in most cells I computed (FRAGILE in the host's baryon mass and the speed), on both footings.
4. Under KFR2's recommended text, satellite galaxies, the SPARC group members and the dwarfs are all NOT GRADED, so the convention as worded changes no word but leaves row 37 and part of G10a resting on cases it declares undecided.
5. The clause that makes that so ("no extended halo") is circular under rule 6, so the gap between the recommended text and the literal reading is a choice of words, not of physics.
6. Row 37's canonical FAILS at R_3 123.9 kpc is a coin with uneven sides: it holds in 72 % of bootstrap seeds, needs the post hoc baryons-only test, and uses an R_3 for twice the record's Milky Way baryons.
7. A second reasonable reading of the text, that Coma's falling clock carries its UDGs through it, makes row 37 FAIL on both footings, whatever the Milky Way's R_3, as XF1 already found in November.
8. The "two self-consistent answers" come from the tidal test the lanes chose, not from rule 6; the record's own adopted re-grade (RGD1) already gives every dwarf its own R_3.
9. If a convention is adopted, its text needs an operational test for "an R_3 of its own" and an explicit statement on hot hosts, or those choices will be made row by row after the numbers are seen.
10. Nothing here changes any word; adopting the convention as worded would, by its own NOT GRADED clause, change none either.

## Corrected text for the claims that do not stand

- **C8:** "G10a: the record holds a host list (CFG393's match of SPARC to Kourkchi-Tully 2017 groups). Under reading L the
  group members inside their host's R_3 with no R_3 of their own move; G10a reads FRAGILE, PASSES -> FAILS in most cells
  (host baryons and speed). Under reading K they are NOT GRADED. G10c and G10d: NOT EVALUABLE (no host list)."
- **C9:** "Hosted rows beyond H1-H12: G10a's SPARC group members (word would change under L), GFC1 / GFC2 globulars,
  OORT1 / OORT4, scorecard rows 11-13, 31, 39-41 (no word change found or not evaluable)."
- **C11:** "Under reading L the convention reaches hosted galaxies XF1 never graded (SPARC group members) and changes G10a's
  word there; under reading K it adds R_3 and R_A bookkeeping to XF1's reading and grades no satellite."

## What I could not check

- FLD1's shell construction behind R_3 (I used RGK1's committed grid as the first input) and the extrapolation of R_3
  below log M_b 7 (every dwarf; Ursa Minor's and Sculptor's test-A cuts sit at 0.5-2 %, inside the fit's 1.7 % residual).
- PD1's exact SPARC grader (QX8 fits, weights): mine is an approximation; the rise is printed on my base and transferred
  to PD1's base (D1). The two disagree on the word in several (a)-mass cells.
- The baryons of group hosts (bracketed by two stated assumptions), 3D distances, satellites' true speeds, T15-only matches.
- Coma's own-R_3 test with V_h = 1400 km/s (stated); a partial-moving Coma class (only the all-moving case is in the record).
- Rows 34 (LMC), G1 / G3 moving-Sun brackets (MS3), the mu_K = 0 transonic cells, KiDS / Euclid satellite shares,
  cluster members under the falling-clock reading, and any nonlinear core inside R_A.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
