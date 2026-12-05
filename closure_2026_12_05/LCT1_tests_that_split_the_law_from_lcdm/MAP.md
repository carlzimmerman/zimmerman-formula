# LCT1 MAP: ten tests said to split the law from LCDM, against what the record already holds

> **Information only.** Copies words and numbers from the record; computes nothing; changes no row or gate word; adopts
> nothing. kappa = 1/2 and the share 5.41 FITTED. Footings never pooled (canonical a0 9.3603e-11, alt 1.1312e-10 m/s^2).
> Rule 6 and P9 stay ADOPTED. Cold dark energy is a gravitating field component, never a particle; cold dark matter is
> LCDM's own. Nothing here says the data favour either side.

**How.** Criteria `FROZEN_CRITERIA.md` (77f1a671db, committed alone first); rows 9 and 10 by departure D1 (e2ce420097).
Every `path:line` "excerpt" below is checked verbatim by `check_lct1.py` at origin/main **4b78b6fcd1**
(`check_lct1.out`; the planted-error twin `check_lct1_TWIN.out` must fail). Status words: DONE / DONE BUT NOT
DIAGNOSTIC / OPEN AND RUNNABLE ON DISK / OPEN, NEEDS DATA NOT ON DISK. Prediction tags: PREDICTION / FIT / BY
DEFINITION / FROM THE LITERATURE (PROVISIONAL). Three predictions per row: the **bare law** (the law everywhere with an
external-field effect, no cold component), **form B** as adopted (RTS1), and **LCDM**. Where form B and the bare law
differ, both are given. "NOT IN THE RECORD" means no line of the record states it.

## The map in one table

| # | test | status | the record's word | what would split the two sides |
|---|---|---|---|---|
| 1 | a0 and the BTFR zero point at z 1-3 | DONE BUT NOT DIAGNOSTIC (on-disk samples); OPEN, NEEDS DATA NOT ON DISK (clean deep rotators at z about 2.5; per-galaxy MUSE-DARK curves) | L189Z1 FORM B ZERO POINT = 0.00, DOES NOT SEPARATE under Lambda; row 26 EQUALS THE LAW, MUSE-DARK's published rise against the law; Z2ETA UNDECIDED | form B 0.00 dex against LCDM's +0.23 to +0.33 dex at z 2.5, on a few clean deep-MOND rotators |
| 2 | Milky Way K_z with Gaia DR4 | DONE BUT NOT DIAGNOSTIC | KZD1: NO VERDICT for form B, LEVEL against LCDM's predicted halo, every row, both footings | none in the vertical force: the record's own addendum says no vertical statistic separates them |
| 3 | Milky Way outer rotation-curve slope with DR4 | DONE | MWB1 every row NOT DIAGNOSTIC; LFL1 LEVEL / LEVEL; OCR1 LEVEL (FRAGILE); MWD1 NO VERDICT (DISTANCE SCALE) | a distance scale beyond about 13 kpc good to a few per cent, and the BHB / RR Lyrae disagreement resolved |
| 4 | external-field effect, satellites against isolated dwarfs | DONE | rows 35 NO POWER, 36 FAILS, 37 PASSES; XF1 FAIL / FAIL (moving host); MVG1 B FAILS ON THE HOSTED ROWS (under MOVE); CFG393 satellites +0.03 dex, NON-DISCRIMINATING | the frame question for hosted systems (open) decides form B's own prediction before any data can |
| 5 | tidal dwarf galaxies | DONE | CFG936: NOT DIAGNOSTIC (BELOW THE LAW), ROBUST; six TDGs 0.69 / 0.73 dex below the law, at Newton | older TDGs with good kinematics; form B's own rule for debris (rule 5's "no charge" against rule 6) is not fixed by an adopted line |
| 6 | RAR residuals against galaxy properties | DONE (AF1, plain law: no SPARC survivor); OPEN AND RUNNABLE ON DISK (the exact grader per galaxy, measurement properties, group membership, intrinsic scatter) | AF1: SPARC has no survivor; CFG393 NON-DISCRIMINATING | a residual trend with a physical property beyond errors that one side predicts and the other does not; run in Part B |
| 7 | bar pattern speeds and dynamical friction | DONE BUT NOT DIAGNOSTIC | CFG560: NO FRICTION SIGNAL, does not separate; h29: MaNGA R tracks its own error | Tremaine-Weinberg pattern speeds with bar lengths free of the systematic h29 found |
| 8 | weak lensing to 1 Mpc around isolated galaxies | DONE | G11a FAILS for form B and for the unfitted LCDM comparator; host-free lenses: not separated (twelve LCDM variants) | a lens sample whose isolation is measured, not photometric; the record finds the 0.5-1.1 Mpc gap lives in the lens selection |
| 9 | leading / trailing tidal-tail asymmetry of open clusters (D1) | DONE BUT NOT DIAGNOSTIC (DR2-era member lists on disk); OPEN, NEEDS DATA NOT ON DISK (DR4 tail members) | h39: sign seen in every list, significance and amplitude not robust; owner 11-28: no form B prediction computed | form B is screened (Newton) at the parsec scale on its "no charge" reading; a robust asymmetry would cut against form B and LCDM alike, and toward the bare law only if larger than its own 1e-3 static estimate |
| 10 | outer dispersion profiles of distant halo globular clusters (D1) | DONE | D10: AQUAL excluded in all 18 cells; no finite L* beats Newton; G6 PASSES for both sides | none left in the record's sample: form B's L* is set by these clusters (G6 BY DEFINITION); more distant clusters with deep profiles would test the screen |

Rows 1-8 are the owner's pasted list; rows 9-10 were added by departure D1. Part B (Part B's own files) runs test 6.

## 1. a0 and the BTFR zero point at z about 1 to 3

**The record.**
- Form B's a0 is constant: `closure_2026_12_03/AZT1_a0_of_z_consistency/RESULT.md:32` "**Form B's high-z prediction is the Lambda case: Delta = 0.00 dex**"
- `closure_2026_12_03/L189Z1_highz_btfr_zero_point/RESULT.md:50` "Zero-point word, both footings: **FORM B ZERO POINT = 0.00**"
- Separation from LCDM's lower edge: `closure_2026_12_03/L189Z1_highz_btfr_zero_point/RESULT.md:39` "against LCDM's lower edge +0.23 at z = 2.5." and `closure_2026_12_03/L189Z1_highz_btfr_zero_point/RESULT.md:43` "| canonical | Lambda | -0.113 to +0.069 | 0.161 | **DOES NOT SEPARATE**" (the alt row also reads DOES NOT SEPARATE under Lambda; SEPARATES AT 0.10 ONLY only with DESI's evolving dark energy, which is the law's row, not form B's).
- Row 26 (MUSE-DARK, 0.5 < z < 1.3): `closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md:184` "As published, the rise excludes the law on both footings." The same row says the rise would count against constant-a0 MOND too, not against LCDM, and that per-galaxy data are unreachable.
- RC100: `STANDING.md:350` "What survives is a ~3σ trend against ΛCDM halos that do not evolve, from one survey."
- The decisive point: `STANDING.md:416` "framework 0.00 (DEC −0.09) vs ΛCDM-native +0.33 dex"; and on disk `STANDING.md:285` "The registered deep-rotator BTFR test is DATA-GATED: 0 of 2–4 clean rotators on disk" and "a live threat until the clean rotators land" (`STANDING.md:285`).

**Predictions.**
- **bare law** [PREDICTION]: a0(z) proportional to sqrt(rho_DE(z)): flat under Lambda; with DESI's evolving dark energy it falls (L189Z1's DESI rows -0.04 to -0.10 dex).
- **form B** [PREDICTION]: Delta = 0.00 dex at every z (a0 a coefficient of the action; AZT1 P1-P3); kappa = 1/2 is a global FIT.
- **LCDM** [FROM THE LITERATURE (PROVISIONAL)]: the zero point moves up with z, +0.23 dex (lower edge) to +0.33 dex at z 2.5, as the record quotes it (L189Z1, STANDING:416); the record also notes LCDM would need halo dilution to mimic a flat a0.

**Status.** DONE BUT NOT DIAGNOSTIC on the samples on disk (KMOS3D, KROSS, RC100, the MUSE-DARK figure reads); OPEN,
NEEDS DATA NOT ON DISK for the clean deep-rotator BTFR at z about 2.5 and for MUSE-DARK's per-galaxy curves (NEEDS.md).
**Cuts against the framework:** MUSE-DARK's published rise (row 26), and the on-disk BTFR proxy displaced +0.64 dex
(STANDING:285). **Cuts against LCDM:** RC100's ~3 sigma trend against non-evolving haloes (one survey).

## 2. Vertical force K_z in the Milky Way disc with Gaia DR4

**The record.**
- `closure_2026_12_02/KZD1_vertical_force_self_built/RESULT.md:3` "**Verdict: NO VERDICT for form B and LEVEL against LCDM's halo predicted in advance, on every row and both footings.**"
- `closure_2026_12_02/KZD1_vertical_force_self_built/RESULT.md:13` "vertical statistic can separate form B from LCDM**: form B's bracket contains two round readings (RM-v, RM-phi)" (the addendum's finding, written before the data, that no vertical statistic separates them).
- `closure_2026_12_02/KZD1_vertical_force_self_built/RESULT.md:28` "| K_z(R0, 1.1) (MW11) | 72.0 +- 1.6 stat +- 14.1 total |" (form B RM-v 68.2-79.9 / 69.7-81.4; LCDM's predicted halo 71.2-84.7; the parallax-bias term dominates the error).
- The retired v3s phantom disc failed this row: `covariant_push_2026_10_22/V3S_FINAL_VERDICT_2026-10-24.md:49` "K_z(1.1 kpc) 92–97 vs 66.4 ± 2.2; outer slope excluded (Z −3.9 to −4.6)". That reading (PD) is not form B's at P9.

**Predictions.**
- **bare law** [PREDICTION]: the law's phantom density sits in the disc (a flattened "phantom disc", the retired PD reading: K_z(R0, 1.1) 84.6-100.3 in KZD1's units), 8-11 stat sigma above DR4's 72.0 as information.
- **form B** [PREDICTION]: rule 6 places the cold component as the law's own halo; the round readings RM-v / RM-phi give 64.8-81.4.
- **LCDM** [PREDICTION]: LFL1's halo predicted in advance (Moster-type, best of four preset masses, no curve fit): 71.2-84.7.

**Status.** DONE BUT NOT DIAGNOSTIC: form B's round readings sit on LCDM's predicted halo by the record's own forecast.
**Cuts against the bare law:** the phantom-disc reading sits 8-11 stat sigma above DR4 (no label; KZD1 information
line). **Cuts against both:** H = 1.36 sits about 3 stat sigma above every model, inside the parallax-bias systematic.

## 3. Slope of the Milky Way's outer rotation curve with Gaia DR4

**The record.**
- `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/RESULT_MILKY_WAY_2026-12-02.md:23` "every row NOT DIAGNOSTIC | every row NOT DIAGNOSTIC |" (MWB1's sealed rows, slopes 15-22 and 15-27.5 included).
- `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/RESULT_MILKY_WAY_2026-12-02.md:24` "vector LEVEL (chi2 form B 7.72, best predicted halo 7.24, Delta -0.48)" (alt 7.01 vs 7.24).
- The freedom on LCDM's side: `closure_2026_11_28/LFL1_like_for_like_milky_way/FROZEN_CRITERIA.md:41` "L takes the best of its four masses."
- Outer halo slope, RR Lyrae 20-80 kpc: `closure_2026_12_02/OCR1_outer_curve_cepheids_rrlyrae/RESULT.md:8` "## Headline H1 (A1 + A2): LEVEL (FRAGILE), both footings"; `closure_2026_12_02/OCR1_outer_curve_cepheids_rrlyrae/RESULT.md:17` "the RR Lyrae curve **rises** (V30 / V40 / V50 / V60 = 165.7 / 170.6 / 174.5 / 177.7" (km/s); and `closure_2026_12_02/OCR1_outer_curve_cepheids_rrlyrae/RESULT.md:22` "**The two halo tracers disagree.**" (BHB s = -0.157, inside LCDM's band; 3.0 sigma apart).
- Design B: `closure_2026_12_03/MWD1_milky_way_decision_design/RESULT.md:3` "**Canonical: NO VERDICT (DISTANCE SCALE); as computed: LEVEL (Delta -0.43), FRAGILE."

**Predictions.**
- **bare law** [PREDICTION]: the law on the record's baryon census; inside 82 kpc the Milky Way is inside its R_3, so form B and the bare law give the same curve.
- **form B** [PREDICTION]: the same (nothing fitted to the curve; a census baryon scale s in 0.895-1.105 shared with the halo).
- **LCDM** [PREDICTION]: LFL1's predicted halo (best of four preset masses chosen on the data; no rotation-curve fit). MWB1's NFW is a FIT (two parameters fitted to DR3) and is not used for a word.

**Status.** DONE. Every registered word is LEVEL, NOT DIAGNOSTIC or NO VERDICT. **Cuts against LCDM:** the RR Lyrae curve
rises where both predictions fall, and sits nearer form B's band (d_B 2.8 vs d_L 3.3; LEVEL by the frozen rule).
**Cuts against form B:** the BHB tracer sits inside LCDM's band, 1.3 sigma below form B's; the DR4 GSP-Phot distance
bracket reads PREDICTED HALO PREFERRED on canonical (MWD1, FRAGILE).

## 4. External-field effect: satellite against isolated dwarfs

**The record.**
- Row 35: `closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md:195` "| 35 | MW ultra-faints, M31 bright dwarfs | RB2, DG1, DSB1, CRACK-1 |" (word NO POWER on the owner's decision of 2026-11-14).
- Row 36: `closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md:196` "Rule 6 does not touch them: form B's fail stays."
- Row 37: `closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md:197` "| 37 | Coma UDGs, MW classical dwarfs | RB2, DSB1 |" (the cell reads B CONSISTENT / B CONSISTENT; word PASSES).
- A moving host: `closure_2026_11_08/XF1_moving_host_field/RESULT.md:10` "**Label: FAIL (canonical) / FAIL (alt), by C3 and C1.**"
- Under MOVE: `closure_2026_12_05/MVG1_hosted_rows_under_move/RESULT.md:22` "Lane label: B FAILS ON THE HOSTED ROWS."
- The frame question is open: `closure_2026_12_05/RTS1_relativistic_theory_specification/FORM_B_RELATIVISTIC_THEORY.md:264` "7. **The clock's rest frame for systems inside a host** is not fixed by an adopted statement."; and SPARC's group members: `closure_2026_12_05/HSG2_hosted_systems_independent_review/REVIEW.md:85` "3. Under the literal reading, those group members lose their boost"
- SPARC satellites: `campaign_fresh_gravity/CFG393_group_catalogue_rar/README.md:3` "## Verdict: NON-DISCRIMINATING on both footings."; `campaign_fresh_gravity/CFG393_group_catalogue_rar/README.md:31` "Satellites, cross-check only: they sit +0.03 dex above field (+1.2 to +1.3 sigma)."; `campaign_fresh_gravity/CFG393_group_catalogue_rar/README.md:32` "The record's directional-EFE test is quoted, never averaged: +2.95 once, WALLABY -1.70."

**Predictions.**
- **bare law** [PREDICTION]: hosted dwarfs and satellites sit below the isolated law by the static external-field effect (negative offset, larger for weaker internal fields).
- **form B** [PREDICTION, reading-dependent]: with a static hosted state, rows 35-37 as graded (35 high, 36 low, 37 consistent); under MOVE every swept dwarf reads Newton on its stars (MVG1); under KFR2's proposed text satellites are NOT GRADED. No adopted line picks one (RTS1 section 8 item 7).
- **LCDM** [FROM THE LITERATURE (PROVISIONAL)]: satellites keep (stripped) haloes; no external-field effect in GR. The record grades no LCDM halo on rows 35-37 (NOT IN THE RECORD as a graded word).

**Status.** DONE (every row graded; the words above). Not a split until the frame question is settled. **Cuts against
form B:** row 36 (DF2, DF4, NGC 147, IC 1613 low by more than twice their errors) FAILS; under MOVE rows 35 and 37 fail
by over a dex. **Cuts against the bare law:** CFG393's satellites sit +0.03 dex, not the negative EFE sign (not
significant). **Cuts against LCDM:** NOT IN THE RECORD (DF2 and DF4's low dispersions are LCDM's tension in the
literature, not graded here).

## 5. Tidal dwarf galaxies

**The record.**
- `campaign_fresh_gravity/CFG936_below_law_systems/README.md:9` "NOT DIAGNOSTIC (BELOW THE LAW), ROBUST, on both footings.**"
- `campaign_fresh_gravity/CFG936_below_law_systems/README.md:10` "The six Lelli+15 TDGs sit at mean Δ = **−0.690 ± 0.078 dex** (canonical) and **−0.728 ± 0.079** (alt)." (8.8 and 9.2 sigma below the law).
- The bare law's external field does not rescue them: `campaign_fresh_gravity/CFG936_below_law_systems/README.md:25` "| (iii) EFE: **declared contrast, not a framework route** | FAILS / FAILS [FRAGILE] |"
- Form B's reading before rule 6: `closure_2026_11_10/THEORY_ASSEMBLED_2026-11-10.md:42` "| DF2, DF4, young tidal dwarfs | debris that brought no charge: Newton (rule 5) |", with the label "comes from outside the theory"; the kill line: `closure_2026_11_10/THEORY_ASSEMBLED_2026-11-10.md:112` "A tidal dwarf older than about 1 Gyr with good kinematics that sits on the law instead of at Newton"

**Predictions.**
- **bare law** [PREDICTION]: boosted, about 0.7 dex above Newton at g_bar/a0 0.015-0.07; with the external field still too high (CFG936 route iii FAILS).
- **form B** [PREDICTION, not fixed]: rule 5's "a body that brought no charge has no halo" gives Newton; rule 6 (adopted after that line) gives a system slower than v* the law's own halo inside its R_3, which would sit at the law; and TDGs are hosted (frame question). No adopted line says which applies; scorecard rows do not grade TDGs.
- **LCDM** [FROM THE LITERATURE (PROVISIONAL)]: Newton: TDGs form from disc baryons and carry little dark matter (the standard reading quoted with Lelli et al. 2015's data).

**Status.** DONE (CFG936, same data, a frozen word); not re-run. **Cuts against the bare law** at 8.8 / 9.2 sigma.
**Cuts against form B** only on the rule-6 reading, which the record has not adopted for debris. **Cuts against LCDM:**
nothing in the record; the data sit where LCDM's literature reading puts them.

## 6. RAR residuals against galaxy properties

**The record.**
- `rebuild_2026_10_22/AF1_residual_search/README.md:35` "- **SPARC has no survivor.** Within-galaxy ly -0.20, lell +0.23, mock 0.17, p about 1e-3 and 3e-3, fail Holm." AF1 tested morphology, a surface-density variable, environment, gas share and y on the plain law at fixed Upsilon with BF1's cuts; it did not test inclination, distance, quality flag or CFG393's group classes, and it did not use the exact field.
- The grader: `closure_2026_11_09/OWNER_DECISION_2026-11-09_FINAL_FORM_B.md:25` "pass, rms 0.0563 / 0.0558 against a line of 0.0660"; the fixed-Upsilon row `closure_2026_11_06/QX8_sparc_exact_field/README.md:22` "| canonical, fixed U = 0.50 rms / mean residual | 0.1124 / +0.0504 | 0.1181 / +0.0594 |"
- Group centrals against field: CFG393 NON-DISCRIMINATING (row 4 above).
- LCDM's RAR scatter: `closure_2026_12_02/LNG1_lcdm_no_go/RESULT.md:22` "After the escapes, the best LCDM recipe is Moster + DC14, the only one passing the scatter clause"; `closure_2026_12_02/LNG1_lcdm_no_go/RESULT.md:13` "| Moster + NFW (DMO) | 0.410 | 0.207 | 0.096 | -2.03 | no (fails scatter) |"

**Predictions.**
- **bare law** [PREDICTION]: no residual correlation with any galaxy property beyond errors, selection and the spread of stellar M/L; with the external-field effect, group members low.
- **form B** [PREDICTION]: inside R_3 (every SPARC galaxy) the same law on the exact field (QX8's T lowers the prediction in low-surface-density discs); hosted members depend on the frame question (row 4).
- **LCDM** [FROM THE LITERATURE (PROVISIONAL)]: per property NOT IN THE RECORD; the literature found in one search reports abundance-matching mocks over-predicting the RAR's scatter (Desmond 2017) and intrinsic scatter about 0.06-0.08 dex in simulations (Stone and Courteau 2019); LNG1's DMO haloes fail the scatter, DC14 feedback passes it.

**Status.** DONE for AF1's variables on the plain law (no survivor); OPEN AND RUNNABLE ON DISK for the record's exact
grader per galaxy with measurement properties, CFG393's group classes and an intrinsic scatter. **Chosen for Part B**
(the only row that meets the choice rule: the predictions differ in the scatter and the group sign; 140-175 galaxies on
disk; the same grader has not been run against properties).

## 7. Bar pattern speeds and dynamical friction

**The record.**
- `campaign_fresh_gravity/CFG560_bars_friction_darkfraction/README.md:11` "**Verdict: NO FRICTION SIGNAL.**"; `campaign_fresh_gravity/CFG560_bars_friction_darkfraction/README.md:18` "It does not separate settling from ΛCDM, as declared."
- The data's own problem: `hunt_2026/h29_fast_bars.out:10` "R is strongly correlated with its OWN published uncertainty: corr(R, sigma) = +0.643, median sigma/R = 0.354" (the best-measured MaNGA bars include R < 1, which h29 calls dynamically impossible).
- Bar class and the Upsilon miss: `rebuild_2026_10_22/BT1_bar_split/README.md:1` "# BT1_bar_split: UNBARRED SHARE THE MISS."

**Predictions.**
- **bare law** [PREDICTION]: no halo particles, so no dynamical friction on bars: bars stay fast (R = R_CR / a_bar below about 1.4).
- **form B** [PREDICTION, not fixed]: rule 6 places a cold component inside R_3 but no adopted line says whether it absorbs a bar's angular momentum (the record's TFD3 exchange lanes are not a bar prediction). NOT IN THE RECORD as a number.
- **LCDM** [FROM THE LITERATURE (PROVISIONAL)]: friction against the halo slows bars (R above 1.4 expected in many simulations); fast observed bars are LCDM's reported tension in that literature.

**Status.** DONE BUT NOT DIAGNOSTIC: the on-disk Tremaine-Weinberg samples (MaNGA 210 bars, CALIFA) are dominated by
bar-length and error systematics (h29), and CFG560 sees no friction signal either way. Better pattern speeds need data
not on disk (NEEDS.md).

## 8. Weak lensing to 1 Mpc around isolated galaxies

**The record.**
- `closure_2026_11_24/KRR1_kids_large_radius_reread/RESULT.md:13` "z 0.3, k 2 and 3)** | **STILL FAILS** | **STILL FAILS** |" and `closure_2026_11_24/KRR1_kids_large_radius_reread/RESULT.md:15` "| LCDM comparator (unfitted Moster + Duffy halo) | FAILS | FAILS |", limited by `closure_2026_11_24/KRR1_kids_large_radius_reread/RESULT.md:82` "This crude comparator says nothing about LCDM in general."
- `closure_2026_12_03/KSY1_kids_outer_systematics/RESULT.md:21` "- **G11a as a whole still FAILS on host-free lenses.**"; `closure_2026_12_04/HFG1_host_free_g11a_own_errors/RESULT.md:4` "- **canonical:** FAILS AROUND HOST-FREE LENSES; ISOLATION CONVERGED."
- Head to head: `closure_2026_11_15/BCS1_bounded_closure_statement/BOUNDED_CLOSURE_STATEMENT.md:94` "on KiDS DR4 bright's 40,667 host-free lenses the two are not separated (twelve LCDM variants, Delta chi2 from -6.9"
- Rule 6's structure: `closure_2026_12_05/FMC6_kids_line_for_form_c_layouts/RESULT.md:3` "KiDS ADMITS THESE FORM C LAYOUTS:"

**Predictions.**
- **bare law** [PREDICTION]: the law's isothermal-like excess surface density out to the external field's reach; the record grades it FAILS on B21's pooled points too (form A, KRR1).
- **form B** [PREDICTION]: the law inside R_3, the reference layout beyond (rule 6); G11a FAILS, G11c (lensing = dynamics) PASSES with weak power.
- **LCDM** [PREDICTION]: an unfitted Moster + Duffy halo (externally calibrated) FAILS the same raw profile; B21's fitted haloes (FIT, two parameters per bin) are not graded by the record.

**Status.** DONE. G11a FAILS on both sides; the host-free head-to-head is not separated. Not a split on these data.

## 9. Leading and trailing tidal tails of nearby open clusters (departure D1)

**The record.**
- `hunt_2026/h39_open_cluster_tails.out:33` "39d the leading tail carries more stars in every cluster and every member list measured" (Hyades, Praesepe, Coma Ber; DR2-era member lists on disk).
- `hunt_2026/h39_open_cluster_tails.out:34` "Two nulls bracket it and they disagree by a factor of five" and `hunt_2026/h39_open_cluster_tails.out:35` "Two independent member lists for the SAME cluster, the Hyades, give asymmetries a factor of three apart"
- The static external field's own reach: `hunt_2026/h39_open_cluster_tails.out:13` "39b AGAINST INTEREST, and it is the decisive number in this item:" (the static EFE asymmetry is 6e-4 to 1e-3, far below the measured +0.10 to +0.45).
- Form B: `prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-28_DR4_LAST_PREDATA_ITEMS.md:48` "Form B has no computed prediction for open clusters, globular clusters or their tidal tails."
- Pal 5 (a halo globular, not an open cluster): `closure_2026_12_05/P5T1_pal5_tail_asymmetry_forecast/RESULT.md:28` "The largest form-B excess over Newton in the escape proxy is about 0.002," and under MOVE `closure_2026_12_05/P5T1_pal5_tail_asymmetry_forecast/RESULT.md:6` "under CQ2's MOVE reading form B is Newton for Pal 5"

**Predictions.**
- **bare law** [PREDICTION]: a static-EFE asymmetry of 6e-4 to 1e-3 (h39); the larger published MOND asymmetries come from N-body runs with the full time-dependent field [FROM THE LITERATURE (PROVISIONAL): Kroupa et al. 2022 report a leading-tail excess in MOND runs and near-symmetric Newtonian tails].
- **form B** [BY DEFINITION, not computed]: the owner's line of 2026-11-28 says no form B prediction exists. On rule 5's "no charge, no halo" reading a disc-born cluster is Newtonian; its tidal radius (9-12 pc) lies inside the screen L* (25 pc), so the adopted theory gives Newton there. The screening margin was computed for binaries to 30 kAU, not at the parsec scale.
- **LCDM** [FROM THE LITERATURE (PROVISIONAL)]: Newton with the Galaxy's tide: tails near symmetric up to epicyclic and orbital effects, with no dark matter in the clusters.

**Status.** DONE BUT NOT DIAGNOSTIC on the member lists on disk (the asymmetry's sign repeats; its significance and size
do not); OPEN, NEEDS DATA NOT ON DISK for DR4 tail members with a common selection (NEEDS.md). A robust large asymmetry
would cut against form B and LCDM alike; it would bear on the bare law only once its own N-body prediction were computed,
which the record has not done.

## 10. Outer dispersion profiles of distant halo globular clusters (departure D1)

**The record.**
- `doors_push_2026_10_22/D10_native_Lstar/README.md:18` "**AQUAL (L★ = 0) is excluded in all 18 cells** (Δχ² 4.9–22.8). **No finite L★ beats Newton**"
- `doors_push_2026_10_22/D10_native_Lstar/README.md:20` "**The constraint is Pal 4 and Pal 14.** Δχ² at AQUAL: Pal 4 12.8, Pal 14 5.3, NGC 2419 1.4"
- Form B: `closure_2026_12_05/RTS1_relativistic_theory_specification/FORM_B_RELATIVISTIC_THEORY.md:205` "the law, with L* at D10's floor | passes by construction of L* | G6 PASSES |"
- Under the frame convention: `closure_2026_12_05/HSG2_hosted_systems_independent_review/REVIEW.md:49` "| G6 | Pal 4, Pal 14, NGC 2419 | PASSES / PASSES |"

**Predictions.**
- **bare law** [PREDICTION]: deep-MOND boosted dispersions where both internal and external fields are below a0 (Pal 4, Pal 14 at 70-110 kpc); D10 excludes this (AQUAL, L* = 0) in all 18 cells.
- **form B** [BY DEFINITION]: L* is set at D10's 95 % floor from these very clusters, so they read Newton-like by construction (G6 PASSES); under MOVE the clusters are Newton.
- **LCDM** [PREDICTION]: Newton with no dark matter in the clusters (G6 PASSES on the record's Newton line; the M/L prior is the same bracket on both sides).

**Status.** DONE on the record's sample (Baumgardt profiles on disk). Not a split: both sides read Newton there, form B
by construction. A test of the screen would need clusters farther out or deeper profiles (NEEDS.md).

## What cuts against each side, at equal strength (from the rows above only)

| against the framework (bare law or form B) | against LCDM |
|---|---|
| MUSE-DARK's published a0 rise (row 26), and the on-disk BTFR proxy at +0.64 dex (test 1) | RC100's ~3 sigma trend against non-evolving haloes (test 1) |
| the bare law's phantom disc 8-11 stat sigma above DR4's K_z (test 2, information) | the DR4 RR Lyrae curve rises where LCDM's predicted halo falls (test 3, LEVEL) |
| row 36 FAILS; under MOVE rows 35 and 37 fail by over a dex (test 4) | rows 35-37: no LCDM halo graded (NOT IN THE RECORD) |
| TDGs 8.8 sigma below the bare law; form B's debris reading is not fixed (test 5) | DMO haloes fail the RAR scatter; only DC14 feedback passes (test 6) |
| the BHB tracer and the GSP-Phot bracket sit with LCDM's halo (test 3) | fast bars are LCDM's literature tension, not seen cleanly in data on disk (test 7) |
| G11a FAILS beyond 0.5 Mpc (test 8) | the unfitted LCDM comparator FAILS the same KiDS profile (test 8) |
| outer globulars exclude the unscreened law (test 10); form B passes by construction | open-cluster tails lean leading in every list (test 9), not robust |

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
