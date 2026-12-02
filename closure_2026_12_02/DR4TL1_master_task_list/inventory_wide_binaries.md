# DR4TL1: wide-binary family inventory (Gaia DR4, as of 2026-12-02)

Read-only inventory for the master task list. No script of the record was run; no DR4 data exist in the repository; nothing here compares data with a prediction. kappa = 1/2 FITTED; footings never pooled; a Newton-side result is "survives", never "confirmed". Ids P0-P10 and S1-S12 are DR4MAP's (`closure_2026_11_12/DR4MAP_gaia_dr4_registry_map/DR4_MAP.md`); W1-W15 are new. The JSON beside this file holds every field with its citation.

State of the chain when read (13:18 UTC): R0 self-tests done (5/5 files PASS), G1 done (data model saved, spec and manifest written, manifest corrected under the 12-02 decisions), G2 skipped, G3 failing on every attempt; no DR4 data row in the repo.

## 1. Summary table

| id | status today | scorer / step | (a) rule | (b) on path | (c) no owner item | (d) decidable at DR4's N |
|---|---|---|---|---|---|---|
| P0 | SUPERSEDED | O9 | yes | yes | yes | no |
| P1 | WITHDRAWN | none on the release path | yes | no | yes | no |
| P2 | SUPERSEDED | none on the release path | yes | no | yes | no |
| P3 | IN FORCE (row or information, no verdict weight) | O15 (anchor), O9 (pipeline distance lines) | yes | yes | yes | partly |
| P4 | IN FORCE (row or information, no verdict weight) | O9 | yes | yes | yes | no |
| P5 | IN FORCE (row or information, no verdict weight) | O9 | yes | yes | yes | no |
| P6 | IN FORCE (row or information, no verdict weight) | O9 | yes | yes | yes | no |
| P7 | IN FORCE (row or information, no verdict weight) | O9 | yes | yes | yes | no |
| P8 | IN FORCE (row or information, no verdict weight) | O9 | yes | yes | yes | no |
| P9 | IN FORCE (row or information, no verdict weight) | G14 (then read by O15) | yes | yes | yes | no |
| P10 | VOID | none on the release path | yes | no | yes | no |
| S1 | IN FORCE (headline for the adopted theory) | O15 | yes | yes | no | partly |
| S2 | IN FORCE (headline for the adopted theory) | O12 then O15 | yes | yes | no | partly |
| S3 | IN FORCE (row or information, no verdict weight) | R0 (done 2026-12-02, .done_R0 marker) | yes | yes | yes | see row |
| S4 | IN FORCE (row or information, no verdict weight) | O15 (printed as information) | yes | yes | yes | see row |
| S5 | IN FORCE (row or information, no verdict weight) | O15 (information) | yes | partly | yes | no |
| S6 | IN FORCE (row or information, no verdict weight) | G14 | yes | yes | yes | no |
| S7 | IN FORCE (row or information, no verdict weight) | none on the release path (by hand in RESULT) | partly | no | yes | no |
| S8 | IN FORCE (row or information, no verdict weight) | none on the release path (by hand) | yes | no | yes | no |
| S9 | STALE-UNRESOLVED | none on the release path | no | no | no | no |
| S10 | NOT A REGISTRATION | none on the release path | no | no | yes | no |
| S11 | IN FORCE (row or information, no verdict weight) | none on the release path | no | no | yes | no |
| S12 | NOT A REGISTRATION | none on the release path | no | no | yes | no |
| W1 | IN FORCE (headline for the adopted theory) | G11 (rung), G11S (sweep), O12 (sigma_sys), O12r (RUWE info) | yes | yes | yes | see row |
| W2 | IN FORCE (headline for the adopted theory) | G11/G11S/O12 then report | yes | partly | yes | n/a |
| W3 | IN FORCE (row or information, no verdict weight) | none on the release path (by hand, only if the chain stops at G11S/O12) | yes | no | yes | see row |
| W4 | IN FORCE (row or information, no verdict weight) | none on the release path | yes | no | yes | partly |
| W5 | IN FORCE (row or information, no verdict weight) | O16 | yes | yes | yes | see row |
| W6 | IN FORCE (row or information, no verdict weight) | none on the release path | yes | n/a | yes | n/a |
| W7 | IN FORCE (row or information, no verdict weight) | none on the release path (after G8, by hand | partly | no | no | n/a |
| W8 | IN FORCE (row or information, no verdict weight) | G10 | yes | yes | yes | see row |
| W9 | IN FORCE (row or information, no verdict weight) | G5, then G6/G8/G10/G11/G11S | yes | yes | no | n/a |
| W10 | IN FORCE (row or information, no verdict weight) | none on the release path | yes | no | no | n/a |
| W11 | NOT A REGISTRATION | none on the release path | no | no | yes | no |
| W12 | SUPERSEDED | none on the release path | n/a | no | yes | no |
| W13 | STALE-UNRESOLVED | none on the release path | no | no | no | no |
| W14 | WITHDRAWN | none on the release path | n/a | no | no | no |
| W15 | NOT A REGISTRATION | none on the release path | no | no | yes | no |

## 2. Rows

### P0

| field | value |
|---|---|
| predicted | Original 2026-07 targets: framework-MI band 1.05-1.10 (point 1.09); framework-as-MG 1.137 (marked STALE, A4(i)); MOND benchmark 1.33. Frozen error model: sigma_sys 0.02, sigma_tot = sqrt(sigma_fit^2 + 0.02^2); guard zone > 1.20 in the section 1.5 table, later 1.23 (A10). |
| kill / label rule | Section 1.5 z-rule: consistent \|z\| < 2, disfavored \|z\| > 3; 'canonical footing decides; alt footing reported'; stability requirements for any non-Newtonian verdict (ladder < 1 sigma_fit, kappa in [0.95, 1.05], NSS-off probe toward the verdict) else 'systematic-limited, no verdict'. |
| theory | 2026-07 de Sitter-Unruh modified-inertia programme (retired as a target). |
| status today | **SUPERSEDED**: Targets superseded by A1-A10 (DR4MAP P0). The z-rule and error model still bind the arm rows; 'canonical footing decides' read as superseded for the D2 rows by 11-15b Q4. |
| registered | prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md sections 1.1, 1.5 (lines 612-653); first commit f617640aeb 2026-07-16; DOI: 10.5281/zenodo.24248715 (DR4REC1 v1.0, 2026-11-15; archive holds the prereg + 22 amendments, the D2 note, the 11-05/05b/05c/11-15/11-15b decisions, CQ2, CW1, FN6, CFG740/800/816, the kill-line note, the scorers); 10.5281/zenodo.24517096 (DR4REC1 v1.1, 2026-11-24; adds the 11-24 no-fallback decision) |
| scorer | prep_2026/gaia_dr4_prep/wide_binary_pipeline.py (sha256 7c884e0e...) prints these as [7(e)] quoted thresholds; step O9; input wide_binaries_dr4.csv (G8); output pipeline_dr4.log / pipeline_dr4_fitlines.out |
| needs | data: G8 primary catalogue; owner: GO G8 present (OWNER_APPROVAL_DR4.md line 33); O9 is offline |
| crispness | (a) yes: section 1.5 lines 624-653 (b) yes: pipeline [7(e)] lines at O9 (distances only, no verdict word) (c) yes: superseded as target; nothing pending (d) no: section 1.5 line 643-645 forecasts MI vs MG 'likely UNDECIDABLE in DR4'; targets superseded anyway |
| outcome words | Distances only (Amendment 7(e)); no verdict word for a superseded target. |
| task | Copy the [7(e)] distance lines into RESULT_2026-12-02.md as information; no verdict word. Who: release-day chain O9, then the result writer. Done when: pipeline_dr4_fitlines.out committed and quoted. |

### P1

| field | value |
|---|---|
| predicted | A1 gated branch: gamma 1.0004-1.0006 at 2-30 kAU; p = 3 excess beyond about 50 kAU; five falsifiers. |
| kill / label rule | A1's five falsifiers (prereg line 62 onward). |
| theory | Modified inertia, gated branch. |
| status today | **WITHDRAWN**: A6 (2026-08-02, prereg line 475): 'AMENDMENT 1's BASIS IS WITHDRAWN'; A7 lists it as basis withdrawn (DR4MAP P1). |
| registered | prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md Amendment 1 (line 62); first commit 1a018751e2 2026-07-27 (per DR4MAP; not re-checked); DOI: 10.5281/zenodo.24248715 (DR4REC1 v1.0, 2026-11-15; archive holds the prereg + 22 amendments, the D2 note, the 11-05/05b/05c/11-15/11-15b decisions, CQ2, CW1, FN6, CFG740/800/816, the kill-line note, the scorers) |
| scorer | none; step none on the release path; input -; output - |
| needs | data: none; owner: none |
| crispness | (a) yes (withdrawn) (b) no (c) yes (d) no: withdrawn |
| outcome words | Not scored. DR4MAP notes it is still quoted as live in a scorecard section 7 list (text only). |
| task | None on the day; if the scorecard still lists it as live, correct the text after the release (text only). Who: separate text lane. Done when: scorecard says WITHDRAWN. |

### P2

| field | value |
|---|---|
| predicted | Ungated alpha = 2 target 1.0310 (1.0218-1.0472) (A3/A4/A7); A8 moved to 1.1582; A9 MG 1.2139 / 1.2592 provisional. |
| kill / label rule | Section 1.5 z-rule on those targets. |
| theory | Modified inertia alpha = 2, then MG provisional. |
| status today | **SUPERSEDED**: A8 (08-03), A9 (08-09), A10 (08-13) supersede (DR4MAP P2). |
| registered | prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md Amendments 3, 4, 7, 8, 9 (lines 202-899); first commit 2026-07-30 to 2026-08-09 (A3-A9; per DR4MAP); DOI: 10.5281/zenodo.24248715 (DR4REC1 v1.0, 2026-11-15; archive holds the prereg + 22 amendments, the D2 note, the 11-05/05b/05c/11-15/11-15b decisions, CQ2, CW1, FN6, CFG740/800/816, the kill-line note, the scorers) |
| scorer | none; step none on the release path; input -; output - |
| needs | data: none; owner: none |
| crispness | (a) yes (superseded) (b) no (c) yes (d) no: superseded |
| outcome words | Not scored. |
| task | None. Who: -. Done when: - |

### P3

| field | value |
|---|---|
| predicted | Arm A (A10, AQUAL-EFE kernel as modified gravity): gamma_v 1.1614-1.1814 canonical / 1.1917-1.2267 alt; no-verdict edge 1.23. Its floor (1.1614 / 1.1917) is the law-first anchor of the D2 rows (11-05 D2 (a)). |
| kill / label rule | A10 rows; A11(d) table (prereg lines 1141-1149): Arm A falsified (>= 3.8 sigma_tot) for gamma-hat in 1.007-1.056 and (>= 5.5 sigma_tot) <= 1.007 (illustrative at sigma_tot 0.028). In the headline scorer: LAW_FIRST_EXCLUDED iff anchor - gamma-hat >= 3 sigma (sigma with sigma_sys(b)). |
| theory | Bare a0 law as modified gravity with the Galactic external field (not adopted; 'Cassini-dead' per G018, DR4MAP P3). The DR4BR1 branch BL names this reading. |
| status today | **IN FORCE (row or information, no verdict weight)**: Kept unchanged by A11-A22; 11-05 D2 (a) keeps it as the anchor. Its exclusion is printed as 'bare law excluded' inside the headline line. |
| registered | prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md Amendment 10 (line 900), Amendment 11(d) (lines 1136-1149); first commit 40ca6ad7ff 2026-08-13; DOI: 10.5281/zenodo.24248715 (DR4REC1 v1.0, 2026-11-15; archive holds the prereg + 22 amendments, the D2 note, the 11-05/05b/05c/11-15/11-15b decisions, CQ2, CW1, FN6, CFG740/800/816, the kill-line note, the scorers); 10.5281/zenodo.24517096 (DR4REC1 v1.1, 2026-11-24; adds the 11-24 no-fallback decision) |
| scorer | dr4_push_2026_11_05/DP3_release_day/dr4_outcome_map.py (ANCHOR constants line 31) and wide_binary_pipeline.py constants GAMMA_TARGET / _TOP / _ALT / _ALT_TOP / NOVERDICT_EDGE; step O15 (anchor), O9 (pipeline distance lines); input pipeline_dr4.log, sigma_sys_dr4.json; output outcome_map_dr4.out / .json |
| needs | data: G8 catalogue; O12 sigma_sys(b) (needs G10, G11, G11S); owner: GO G8, G10, G11, G11S present (lines 33-36) |
| crispness | (a) yes: A10 band and A11(d) rows; D2 anchor (b) yes: O15 law-first test (c) yes for the row itself (C15 closed by D2 (a)); the release chain has its own open items (see open list) (d) partly: same as the headline law-first edge (DP2: P(decisive) 0.80 at sigma_sys 0.020, 0.40/0.12 at 0.0375). A13(d) at N 30,000: 'DR4 separates A from C decisively' |
| outcome words | Newton-side sky: 'bare law excluded' (law-first reading). Boost inside 1.1614-1.23: 'bare law survives this test'. Above 1.23: no verdict. Information split printed if A3's AQUAL anchors (1.167 / 1.145 canonical, 1.199 / 1.173 alt) read differently; never a second verdict. |
| task | Read the law-first line and the information split from outcome_map_dr4.out; report Arm A's distance lines. Who: release-day chain O9 + O15. Done when: RESULT has the law-first word per footing and the information-split line. |

### P4

| field | value |
|---|---|
| predicted | Arm B (covariant candidate, carrier reading), corrected by A12: 1.0000 +- 0.0025 both footings (1.0025 +- 0.0037 at the sunward gate only). |
| kill / label rule | Killed from above at gamma-hat >= 1.084 (A12(d), prereg line 1244). A12(g): 'Arm B is not a testable arm of this preregistration'; ceilings 1.0450 / 1.0300 'vacuous'. |
| theory | Covariant candidate with coherence length (not adopted). |
| status today | **IN FORCE (row or information, no verdict weight)**: A12 (2026-09-09); kept by A13-A22. |
| registered | prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md Amendments 11 (line 1086) and 12 (lines 1189-1277); first commit 5a865128fc 2026-09-06 (A11); 779e769343 2026-09-09 (A12) (per DR4MAP); DOI: 10.5281/zenodo.24248715 (DR4REC1 v1.0, 2026-11-15; archive holds the prereg + 22 amendments, the D2 note, the 11-05/05b/05c/11-15/11-15b decisions, CQ2, CW1, FN6, CFG740/800/816, the kill-line note, the scorers) |
| scorer | wide_binary_pipeline.py constants GAMMA_B_PRED 1.0000 / GAMMA_B_KILL 1.084 (printed distances); step O9; input wide_binaries_dr4.csv; output pipeline_dr4.log |
| needs | data: G8 catalogue; owner: GO G8 present |
| crispness | (a) yes: kill at >= 1.084 (b) yes: printed by the pipeline at O9 (no verdict word) (c) yes (d) no: A12(g) 'not a testable arm'; sigma_sys 0.020 caps it at 2.25 sigma canonical / 1.50 sigma alt at infinite N (prereg lines 1265-1269) |
| outcome words | Distance lines only. A boost >= 1.084 would kill Arm B by its own row; a Newtonian sky leaves it 'indistinguishable from Newton' (A12(g)), never confirmed. |
| task | Quote the Arm B distance line as information. Who: chain O9 + result writer. Done when: line in RESULT. |

### P5

| field | value |
|---|---|
| predicted | Arm C (A13, hierarchical ownership): gamma_v = 1.000 exactly, pooled 3-30 kAU, both footings and both g_ext. |
| kill / label rule | z_C = (gamma-hat - 1.000)/sigma_tot with frozen sigma_sys 0.020. Illustrative edges at sigma_tot 0.028 (prereg lines 1329-1336): <= 0.916 disfavored; 0.944-1.056 consistent; 1.056-1.084 disfavored, not a kill; 1.084-1.23 falsified IF the frozen stability requirements pass, else 'systematic-limited, no verdict'; > 1.23 no verdict. |
| theory | Hierarchical ownership reading (FG001); DR4OC1 v1.1 section 4 lists 'Embedded systems Newtonian' (PAPER35) as retired. Numerically the same prediction as v3s (CQ2). |
| status today | **IN FORCE (row or information, no verdict weight)**: 11-15 decision section 2: settling-model / Arm C rows 'printed beside the headline as information, with no verdict weight for form B'; where they disagree with the headline both are stated in the same sentence. |
| registered | prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md Amendment 13 (lines 1279-1386); first commit fc64ffaac6 2026-09-27 (per DR4MAP); DOI: 10.5281/zenodo.24248715 (DR4REC1 v1.0, 2026-11-15; archive holds the prereg + 22 amendments, the D2 note, the 11-05/05b/05c/11-15/11-15b decisions, CQ2, CW1, FN6, CFG740/800/816, the kill-line note, the scorers); 10.5281/zenodo.23142564 (PAPER35, hierarchical ownership; README dates it 2026-10-04 v1; its zenodo.json says 2026-09-28-v1) |
| scorer | prep_2026/gaia_dr4_prep/dr4_ready_1/arm_c_rows.py (first commit 7fa07e69f5 2026-10-09); docstring: stability requirements 'NOT evaluated here -- the operator checks them from the log'; step O9; input pipeline_dr4.log; output arm_c_dr4.out |
| needs | data: G8 catalogue; the ladder shifts (G10 manifest) and the NSS-off rung (G11) to check stability by hand; owner: GO G8, G10, G11 present |
| crispness | (a) yes: A13(d) z-rule (b) yes for the rows (O9); the stability requirements are checked by hand only (c) yes: weight settled by 11-15 (d) no for confirmation: A13(e) 'cannot confirm it over Newtonian gravity'; a falsification needs the stability requirements to pass, and DR4MAP C1 records they FAILED on DR3 on both footings (largest ladder shift 0.075 > sigma_fit 0.055) |
| outcome words | consistent / disfavored / falsified (stability passing) / 'systematic-limited, no verdict' / no verdict (guard). A Newtonian result is 'survival', never confirmation (A13(e)); information only for form B. |
| task | Read arm_c_dr4.out; evaluate the section 1.5 stability requirements by hand from the pipeline log and G10 ladder shifts; state in the same sentence as the headline if they disagree. Who: release-day chain O9, then the lead by hand. Done when: RESULT carries the Arm C line, the stability pass/fail, and any disagreement sentence. |

### P6

| field | value |
|---|---|
| predicted | A14(b) derivation-chain ceiling: 1.000 <= gamma_v <= 1.0725 canonical / 1.0900 alt (ceiling at the Solar-System floor of xi). |
| kill / label rule | A14(d) (prereg lines 1469-1474): <= ceiling consistent; ceiling-1.157 (1.174 alt) not a kill; >= 1.157 / 1.174 falsified at every xi IF stability passes, else systematic-limited; > 1.23 no verdict. Reported as distances only (7(e) extended). |
| theory | Derivation chain's filtered law (FP7/FP14); DR4BR1 branch BS. |
| status today | **IN FORCE (row or information, no verdict weight)**: A14 kept by A15-A22; report-only distances. |
| registered | prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md Amendment 14(b),(d) (lines 1412-1474); first commit 30f4cce9f5 2026-09-28 (per DR4MAP); DOI: 10.5281/zenodo.24248715 (DR4REC1 v1.0, 2026-11-15; archive holds the prereg + 22 amendments, the D2 note, the 11-05/05b/05c/11-15/11-15b decisions, CQ2, CW1, FN6, CFG740/800/816, the kill-line note, the scorers) |
| scorer | prep_2026/gaia_dr4_prep/dr4_ready_1/amdt14_distances.py (6e515fd8fb 2026-10-03); step O9; input pipeline_dr4.log; output amdt14_dr4.out |
| needs | data: G8 catalogue; owner: GO G8 present |
| crispness | (a) yes (b) yes (O9; distances only) (c) yes (d) no for confirmation: A14(e) 'The frozen statistic cannot confirm the chain or fix xi'; a Newtonian result only bounds xi >~ 0.036 / 0.047 pc |
| outcome words | Distances to 1.0725 / 1.0900; 'falsified at every allowed xi' only at >= 1.157 / 1.174 with stability passing; no verdict word otherwise. |
| task | Quote amdt14_dr4.out distances. Who: chain O9. Done when: line in RESULT. |

### P7

| field | value |
|---|---|
| predicted | Anisotropy-sign falsifier (A2(f), 3(c), 8(f), arm-updated A11(d2)): sample-level perpendicular-dominant, magnitude +0.0013 to +0.0046 in boost units (MG arm); radius-resolved parallel excess in the widest bins is an MG-arm prediction and not the kill. |
| kill / label rule | Opposite-sense anisotropy at >= 3 sigma falsifies the derived EFE (A11(d2), prereg lines 992-1009). A20: quoted only if MEASURABLE (neither projected fit on a grid edge 0.90 / top), else NOT QUOTED. |
| theory | MI / MG arms (not adopted). |
| status today | **IN FORCE (row or information, no verdict weight)**: A20 (2026-10-03) governs quoting. |
| registered | prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md A2(f), A11(d2) (line 992), A20 (lines 1756-1778); first commit f1f104adab 2026-10-03 (A20, per DR4MAP); DOI: 10.5281/zenodo.24248715 (DR4REC1 v1.0, 2026-11-15; archive holds the prereg + 22 amendments, the D2 note, the 11-05/05b/05c/11-15/11-15b decisions, CQ2, CW1, FN6, CFG740/800/816, the kill-line note, the scorers) |
| scorer | pipeline [aniso] lines; amdt14_distances.py prints [A20] measurability; step O9; input pipeline_dr4.log; output amdt14_dr4.out |
| needs | data: G8 catalogue; owner: GO G8 present |
| crispness | (a) yes (b) yes (O9) (c) yes (d) no: A20(a) records every proj-PARALLEL fit on DR3 pinned at the grid floor 0.9000, so the split was not a measurement; the predicted magnitude is +0.0013 to +0.0046 |
| outcome words | MEASURABLE -> reported as registered; NOT MEASURABLE -> 'NOT QUOTED', stating which fit sat on which edge. |
| task | Read the [A20] line; quote the split only if MEASURABLE. Who: chain O9 + result writer. Done when: RESULT has the [A20] status per footing. |

### P8

| field | value |
|---|---|
| predicted | A21 settling working model: gamma = 1.000 (cold fluid cannot be shaped on binary scales). |
| kill / label rule | Scored by Arm C's rows unchanged; 'gamma-hat in 1.084-1.23 with the stability requirements passing falsifies the settling model together with Arm C' (prereg line 1789). |
| theory | 2026-10-06 settling working model; closest registered reading to form B (DR4MAP C2). |
| status today | **IN FORCE (row or information, no verdict weight)**: 11-15 decision: headline for form B is the 11-05 rows; settling-model rows printed beside it as information. |
| registered | prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md Amendment 21 (lines 1780-1795); first commit 347f358871 2026-10-06 (per DR4MAP); DOI: 10.5281/zenodo.24248715 (DR4REC1 v1.0, 2026-11-15; archive holds the prereg + 22 amendments, the D2 note, the 11-05/05b/05c/11-15/11-15b decisions, CQ2, CW1, FN6, CFG740/800/816, the kill-line note, the scorers) |
| scorer | arm_c_rows.py (prints the A21 line); step O9; input pipeline_dr4.log; output arm_c_dr4.out |
| needs | data: as P5; owner: as P5 |
| crispness | (a) yes (b) yes (rows); stability by hand (c) yes (C2 closed by 11-15) (d) no for confirmation (A21(c): 'cannot separate the settling model from Newton, LambdaCDM or Arm B'); falsification as P5 |
| outcome words | As P5: survival, never confirmation; information for form B. |
| task | Same as P5 (one sentence for both). Who: chain O9 + lead. Done when: RESULT line. |

### P9

| field | value |
|---|---|
| predicted | CFG800 R statistic (median v-tilde at r_p/r_M > 1, s <= 50 kAU, over the Newtonian normalisation), scored for CFG740's stiffness construction only. |
| kill / label rule | A22: sigma_R = max(sigma_tot, R's own error); KILLED iff R - 1 >= 0.01 and >= 3 sigma_R; CONSISTENT needs 2 sigma_R <= 0.01 (unreachable). Kill-line note 10-21: sigma_R from N_R. CFG816 criteria: KILLED on the primary but not on the NSS-screened branch, or f_tail differing by > 2 sigma -> 'CONTAMINATION-LIMITED, not KILLED'. 11-15b Q3: CFG816's own label is quoted; the outcome map's recomputed word beside it where different. |
| theory | CFG740 stiff hedgehog (same s^2 form as v3s, older L*). |
| status today | **IN FORCE (row or information, no verdict weight)**: A22; 10-21 kill-line note; D7 N5 (R input = registered catalogue, --declare-neutral non_single_star); 11-15b Q3 (C4 closed). Scope: 'FRAMEWORK KILLED' means CFG740's construction only; never merged with gamma-hat rows. |
| registered | prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md Amendment 22 (lines 1798-1821); campaign_fresh_gravity/CFG800_wb_2026_scoring/FROZEN_CRITERIA.md; campaign_fresh_gravity/CFG816_dr4_r_statistic_scoring/FROZEN_CRITERIA.md; campaign_fresh_gravity/OWNER_DECISION_2026-10-21_DR4_KILL_LINE.md; first commit a553a4a663 2026-10-15 (A22, per DR4MAP); aa71ca5107 2026-10-15 (CFG800); d9eed26ebc 2026-10-16 (CFG816 criteria); 35ea5e1bed 2026-10-21 (kill line); DOI: 10.5281/zenodo.24248715 (DR4REC1 v1.0, 2026-11-15; archive holds the prereg + 22 amendments, the D2 note, the 11-05/05b/05c/11-15/11-15b decisions, CQ2, CW1, FN6, CFG740/800/816, the kill-line note, the scorers) |
| scorer | campaign_fresh_gravity/CFG816_dr4_r_statistic_scoring/cfg816_r.py (bee2b59f2b 2026-10-16), ONCE ONLY; step G14 (then read by O15); input pairs_dr4.csv (O12 make_pair_table.py --declare-neutral non_single_star); output campaign_fresh_gravity/CFG816_dr4_r_statistic_scoring/cfg816_r_dr4_results.json (slot absent today per release_day.log 13:12:30Z) |
| needs | data: G8 catalogue + stage-A per-star file -> pairs_dr4.csv at O12; owner: GO G14 present (OWNER_APPROVAL_DR4.md line 41, commit cd8b7eecf1 2026-12-01) |
| crispness | (a) yes: A22 + CFG816 criteria (b) yes: G14 (c) yes (C4 closed by 11-15b Q3; if the chain stops at G11S/O12, 11-28 D3 says G14 is still run by hand) (d) no on the record's own forecast: A22(d) 'DR4 will most probably return UNDECIDED on R'; kill-line note: at N_R ~2,100 (catalogue N 30,000) sigma_R 0.075 and a kill needs R >= 1.22; DR4's catalogue N is forecast at ~8,000 (DP2), so N_R is smaller still |
| outcome words | KILLED (CFG740's stiffness construction killed; Arms A/B/C and the settling model keep their own rows) / CONTAMINATION-LIMITED, not KILLED / UNDECIDED (neither kill nor survival) / CONSISTENT unreachable. 'Standard MOND excluded' by z against 1.15-1.20 (A22(c)5). |
| task | Run cfg816_r.py --dr4 once on pairs_dr4.csv; quote 'R = .. +- .., N_R ..: CFG816's own label ..' and the scorer's word in the same sentence if different. Who: release-day chain G14 (or by hand under 11-28 D3 if the chain stops). Done when: cfg816_r_dr4_results.json exists and is committed; RESULT has the R sentence. |

### P10

| field | value |
|---|---|
| predicted | Section 2 s^TX boost dipole (DR4-era ephemerides). |
| kill / label rule | Section 2.3 DETECT/KILL bands. |
| theory | MI-era preferred frame. |
| status today | **VOID**: A5 (2026-08-02) voids section 2's bands; review 11-05 'void' (DR4MAP P10). |
| registered | prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md section 2 (lines 1825-1919); first commit f617640aeb 2026-07-16; DOI: 10.5281/zenodo.24248715 (DR4REC1 v1.0, 2026-11-15; archive holds the prereg + 22 amendments, the D2 note, the 11-05/05b/05c/11-15/11-15b decisions, CQ2, CW1, FN6, CFG740/800/816, the kill-line note, the scorers) |
| scorer | prep_2026/gaia_dr4_prep/stx_dipole_template.py (f617640aeb); step none on the release path; input -; output - |
| needs | data: none; owner: none |
| crispness | (a) yes (voided) (b) no (c) yes (d) no: void |
| outcome words | Not scored. |
| task | None. Who: -. Done when: - |

### S1

| field | value |
|---|---|
| predicted | CQ2: v3s wide binaries screened and Newtonian. gamma_r - 1 = 4.450e-5 canonical / 4.013e-5 alt at 30 kAU (V3S-REST); V3S-MOVE gamma_r = 1 exactly. Through the frozen pipeline gamma_inf equals Newton's in every realisation. Scored against Newton = 1.000 (D3 (a)). CQB1 (2026-11-15): margin holds under the adopted Pi^6 blend, numbers unchanged. |
| kill / label rule | CQ2 adds no rule; scored by the D2 rows (S2) as the screened / medium-first reading: SCREENED_EXCLUDED iff gamma-hat - 1 >= 3 sigma and not >= 3 sigma below the anchor; plus the R rule (P9) beside it. |
| theory | v3s (adopted 2026-11-04, 7ac515f958) and form B (adopted 2026-11-09); the word for v3s is form B's word on wide binaries (11-15). |
| status today | **IN FORCE (headline for the adopted theory)**: 11-05 D1 (a); 11-15 'Form B's headline score on Gaia DR4 wide binaries is the 11-05 reading'; CQB1 RESULT 'MARGIN HOLDS, UNCHANGED' (Q6 of 11-15b). |
| registered | cq_lanes_2026_11_04/CQ2_v3s_dr4_seal/SEALED_PREDICTION.md (lines 1-25); prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-15_DR4_FORM_B_READING.md; first commit 532e0dc567 2026-11-04 (criteria); 95303af61c 2026-11-04 (seal); 2800e5d4ea 2026-11-15 (form B reading); DOI: 10.5281/zenodo.24248715 (DR4REC1 v1.0, 2026-11-15; archive holds the prereg + 22 amendments, the D2 note, the 11-05/05b/05c/11-15/11-15b decisions, CQ2, CW1, FN6, CFG740/800/816, the kill-line note, the scorers); 10.5281/zenodo.24517096 (DR4REC1 v1.1, 2026-11-24; adds the 11-24 no-fallback decision) |
| scorer | dr4_push_2026_11_05/DP3_release_day/dr4_outcome_map.py (7b3d933e3f 2026-11-05; criteria d66d012f57); step O15; input pipeline_dr4.log (O9), sigma_sys_dr4.json (O12), cfg816_r_dr4_results.json (G14); output outcome_map_dr4.out, outcome_map_dr4.json |
| needs | data: G3 extract -> G4 -> G5 NSS ids -> G6/G7 cones -> G8 primary -> O9 fit -> G10 sweep -> G11 rung -> G11S seed mean -> O12 sigma_sys(b) -> G14 -> O15; owner: GO G1, G3, G4, G5, G6, G7 (caps), G8, G10, G11, G11S, G14 all present (OWNER_APPROVAL_DR4.md lines 10-41); SKIP G2 present. Whether GO G5's text ('the 6 Amendment 17 counted nss_* tables') covers the 10 release-added counted tables is not determined |
| crispness | (a) yes: D2 rows with D5, gate 0.048 / 0.058, A3.2 robustness (b) yes: O15 (self-test 20/20 PASS on 2026-12-02, release_2026_12_02/selftest_dr4_outcome_map.out) (c) no: open items stand in the way of the chain (G3 failing on the anonymous queue; A16(b) counts null; vari_* tables placement open to the owner; GO G5 scope; solution_type SELECT DISTINCT check), though no open item changes the rule (d) Partly. DP2 (dr4_push_2026_11_05/DP2_n_forecast_triples/README.md lines 22-35, 583697a4f7): DR4 N about 8,000 (7,000-8,600). Canonical, registered sigma_fit model: screened-excluded edge 1.125 (sigma_sys 0.020) / 1.157 (0.0375); DR3-calibrated sigma_fit: 1.157 / 1.184. 'Newton sky P(decisive)' against the bare law 0.80 at sigma_sys 0.020, 0.40 / 0.12 at 0.0375 (alt 0.80 / 0.47); quoted again in 11-05c section 2. At N 30,000 the edges are 1.079 / 1.083 (11-05 section 2a). So a bare-law-size boost (CW1 1.149 / 1.208) is near or above the exclusion edge, and a Newtonian sky is decisive only if sigma_sys(b) lands near 0.020. Against the record: v3s can never be confirmed over Newton (CQ2: NOT SEPARABLE). |
| outcome words | LAW_FIRST_EXCLUDED -> 'Newton side: v3s survives (not confirmed); bare law excluded'; SCREENED_EXCLUDED -> 'boost side: v3s EXCLUDED (screened / medium-first reading); bare law survives this test'; BOTH_EXCLUDED (D5) -> neither reading fits; UNDECIDED / UNDECIDED_GATE / UNDECIDED_ROBUSTNESS -> no verdict word; GUARD_ZONE (>1.23) -> no verdict, never survival; SUB_NEWTON_NO_VERDICT -> pipeline or contamination fault. Form B takes the same word on this row (11-15). If sigma_sys(b) is unavailable: UNDECIDED on each footing (11-24, 12-01). Never 'confirmed'. A split (canonical/alt, gamma-hat/R) is a split with no headline (11-15b Q4). Source: dr4_outcome_map.py lines 38-47; runbook section 2. |
| task | Run the chain to O15; write the headline per footing verbatim into RESULT_2026-12-02.md with the form B sentence, the stability-requirement sentence, and the R sentence. Who: release-day chain (dr4_release_day.sh --run), then the lead. Done when: outcome_map_dr4.out committed; RESULT has 'canonical: <label line>' and 'alt: <label line>' (or 'canonical / alt split; no headline'). |

### S2

| field | value |
|---|---|
| predicted | D2 fork rows on the whole-catalogue gamma-hat: screened excluded iff gamma-hat - 1 >= 3 sigma (not >= 3 sigma below anchor); law-first excluded iff anchor - gamma-hat >= 3 sigma; sigma = sqrt(sigma_fit^2 + sigma_sys(b)^2). Gate sigma_sys(b) < 0.048 / 0.058 (A1). A3: (b) primary; (a), (e), (g2) must agree; stability gate (g3) no verdict weight. |
| kill / label rule | Frozen order: guard > 1.23 -> sub-Newton <= 1 - 3 sigma -> gate -> rows (D5 overlap BOTH EXCLUDED) -> robustness (dr4_outcome_map.py docstring lines 6-8). |
| theory | Law-first vs medium-first fork; scores v3s / form B (S1) and the bare law (P3 anchor). |
| status today | **IN FORCE (headline for the adopted theory)**: 11-05 D1-D6 (a); 11-05b D7/D8 (a); 11-05c seed-mean entry (filed 11-08); 11-15b Q1-Q5 wiring/labels; 11-24 and 12-01 (UNDECIDED if sigma_sys(b) unavailable). |
| registered | prep_2026/gaia_dr4_prep/NOTE_2026-10-22_FORK_SCORING_PRE_DR4.md (rows lines 22-31, A1 lines 90-94, A3 lines 182-205 per 11-05 section 5); first commit 8658130bd0 2026-10-22; DOI: 10.5281/zenodo.24248715 (DR4REC1 v1.0, 2026-11-15; archive holds the prereg + 22 amendments, the D2 note, the 11-05/05b/05c/11-15/11-15b decisions, CQ2, CW1, FN6, CFG740/800/816, the kill-line note, the scorers); 10.5281/zenodo.24517096 (DR4REC1 v1.1, 2026-11-24; adds the 11-24 no-fallback decision) |
| scorer | dr4_push_2026_11_05/DP3_release_day/dr4_outcome_map.py; sigma_sys(b) from dr4_push_2026_11_05/DP3_release_day/dp3_sigma_sys.py (7b3d933e3f) with --nss-off-seed-mean; step O12 then O15; input pipeline_dr4.log; sigma_sys_dr4.json; output outcome_map_dr4.out / .json |
| needs | data: as S1; owner: as S1 |
| crispness | (a) yes (b) yes (c) no: same chain-level open items as S1 (d) Partly. DP2 (dr4_push_2026_11_05/DP2_n_forecast_triples/README.md lines 22-35, 583697a4f7): DR4 N about 8,000 (7,000-8,600). Canonical, registered sigma_fit model: screened-excluded edge 1.125 (sigma_sys 0.020) / 1.157 (0.0375); DR3-calibrated sigma_fit: 1.157 / 1.184. 'Newton sky P(decisive)' against the bare law 0.80 at sigma_sys 0.020, 0.40 / 0.12 at 0.0375 (alt 0.80 / 0.47); quoted again in 11-05c section 2. At N 30,000 the edges are 1.079 / 1.083 (11-05 section 2a). So a bare-law-size boost (CW1 1.149 / 1.208) is near or above the exclusion edge, and a Newtonian sky is decisive only if sigma_sys(b) lands near 0.020. Against the record: v3s can never be confirmed over Newton (CQ2: NOT SEPARABLE). |
| outcome words | LAW_FIRST_EXCLUDED -> 'Newton side: v3s survives (not confirmed); bare law excluded'; SCREENED_EXCLUDED -> 'boost side: v3s EXCLUDED (screened / medium-first reading); bare law survives this test'; BOTH_EXCLUDED (D5) -> neither reading fits; UNDECIDED / UNDECIDED_GATE / UNDECIDED_ROBUSTNESS -> no verdict word; GUARD_ZONE (>1.23) -> no verdict, never survival; SUB_NEWTON_NO_VERDICT -> pipeline or contamination fault. Form B takes the same word on this row (11-15). If sigma_sys(b) is unavailable: UNDECIDED on each footing (11-24, 12-01). Never 'confirmed'. A split (canonical/alt, gamma-hat/R) is a split with no headline (11-15b Q4). Source: dr4_outcome_map.py lines 38-47; runbook section 2. |
| task | As S1 (the rule that produces S1's word). Who: chain O12 + O15. Done when: as S1 |

### S3

| field | value |
|---|---|
| predicted | 11-05 outcome map (arithmetic on S2): at N 30,000, sigma_sys 0.020 canonical: <= 0.917 sub-Newton no verdict; 0.917-1.079 law-first excluded (v3s survives); 1.079-1.083 UNDECIDED; 1.083-1.23 v3s EXCLUDED; > 1.23 guard. Alt overlap 1.083-1.109 BOTH EXCLUDED. Section 2c table: edges move with N and sigma_sys. |
| kill / label rule | Bands are illustrations; the 3-sigma rule of S2 is operative. |
| theory | v3s vs bare law. |
| status today | **IN FORCE (row or information, no verdict weight)**: 11-05 (filed); reproduced by the scorer self-test (20/20, 2026-12-02). |
| registered | prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-05_DR4_FORKS.md sections 2a-2e; first commit 413c1c8e24 2026-11-05; DOI: 10.5281/zenodo.24248715 (DR4REC1 v1.0, 2026-11-15; archive holds the prereg + 22 amendments, the D2 note, the 11-05/05b/05c/11-15/11-15b decisions, CQ2, CW1, FN6, CFG740/800/816, the kill-line note, the scorers) |
| scorer | dr4_push_2026_11_05/DP3_release_day/dr4_outcome_map.py --self-test; step R0 (done 2026-12-02, .done_R0 marker); input none (known answers); output dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/selftest_dr4_outcome_map.out (20/20 PASS) |
| needs | data: none; owner: none |
| crispness | (a) yes (b) yes (R0, done) (c) yes (d) illustration only; the operative forecast is S1's |
| outcome words | As S1; the bands are quoted beside the result at the measured N and sigma_sys(b). |
| task | Quote the edges the scorer prints at DR4's N and sigma_sys(b). Who: chain O15. Done when: RESULT edge lines. |

### S4

| field | value |
|---|---|
| predicted | CW1 bare law (plain QUMOND): 1.149 +- 0.027 canonical / 1.208 +- 0.007 alt; LOC1/LOC3/E55/HALF forms. |
| kill / label rule | Separation labels (CW1 SEALED_PREDICTION.md section 4); 11-05 D2 (a): information, does not anchor the rows. |
| theory | Bare a0 law, unscreened. |
| status today | **IN FORCE (row or information, no verdict weight)**: 11-05 D2 (a). |
| registered | cw_lanes_2026_11_04/CW1_wide_binary_seal_dr4/SEALED_PREDICTION.md (lines 111-112); first commit da6917883b (criteria, per DR4MAP); e7672a30e1 2026-11-04 (seal); DOI: 10.5281/zenodo.24248715 (DR4REC1 v1.0, 2026-11-15; archive holds the prereg + 22 amendments, the D2 note, the 11-05/05b/05c/11-15/11-15b decisions, CQ2, CW1, FN6, CFG740/800/816, the kill-line note, the scorers) |
| scorer | dr4_push_2026_11_05/DP3_release_day/dr4_outcome_map.py INFO_NUMBERS (line 34); step O15 (printed as information); input -; output outcome_map_dr4.out |
| needs | data: as S1; owner: as S1 |
| crispness | (a) yes (information) (b) yes (printed) (c) yes (d) information only; DR4BR1 records the field-solved bare law at 1.1875-1.1950 / 1.2375-1.2425, i.e. above CW1 and above the guard edge on alt |
| outcome words | Information line; no verdict. |
| task | Quote as information. Who: chain O15. Done when: line in RESULT. |

### S5

| field | value |
|---|---|
| predicted | FN6 screening-length window: points 1.00-1.04 (p <= 0.4); alt p 0.45 1.13-1.21; Newton through the same pipeline 0.9919 / 0.9794. |
| kill / label rule | EXCLUDED if \|gamma-hat - gamma_inf\| > 3 sigma_tot at every point; CONSISTENT <= 2 sigma_tot (SEALED_PREDICTION_DR4.md line 8). |
| theory | Power-law screening description (not adopted). |
| status today | **IN FORCE (row or information, no verdict weight)**: 11-05: 'description, not adopted'; D3 (a) Newton = 1.000. |
| registered | finish_2026_11_04/FN6_powerlaw_screening/SEALED_PREDICTION_DR4.md; first commit 7ab147288d 2026-11-04; DOI: 10.5281/zenodo.24248715 (DR4REC1 v1.0, 2026-11-15; archive holds the prereg + 22 amendments, the D2 note, the 11-05/05b/05c/11-15/11-15b decisions, CQ2, CW1, FN6, CFG740/800/816, the kill-line note, the scorers) |
| scorer | dr4_push_2026_11_05/DP3_release_day/dr4_outcome_map.py INFO_NUMBERS (printed text); FN6's own EXCLUDED test has no scorer on the release path; step O15 (information); input -; output outcome_map_dr4.out |
| needs | data: as S1; owner: as S1 |
| crispness | (a) yes (b) partly: numbers printed, the window's EXCLUDED test is not computed by any release-day step (c) yes (d) not stated in the record for DR4's N |
| outcome words | Information; 11-05 section 4: on the boost side 'FN6 alt p 0.45 is the only sealed screening form left in range'. |
| task | Quote as information; optionally compute FN6's EXCLUDED test by hand from its own rule and label it information. Who: lead after O15. Done when: RESULT line. |

### S6

| field | value |
|---|---|
| predicted | CFG740 stiff hedgehog: gamma_v - 1 <= 8.9e-4 at 50 kAU, 2.0e-2 at 236 kAU; falsifiers gamma_v >= 1.01 at s <= 50 kAU; log-slope not 2. |
| kill / label rule | Scored only through R (P9). D7 N7: falsifier 1 beyond ~37 kAU and falsifier 2 not scored. |
| theory | Stiff hedgehog (CFG740), same s^2 form as v3s, older L* 5.754 pc. |
| status today | **IN FORCE (row or information, no verdict weight)**: A22(c)4; 11-05b D7 N7. |
| registered | campaign_fresh_gravity/CFG740_sealed_wb_slope2/ (FROZEN_CRITERIA.md, cfg740_predictions.json sha256 5336fd99...); first commit c4f88c6eed 2026-10-13 (criteria); 1be4101aff 2026-10-13 (seal); DOI: 10.5281/zenodo.24248715 (DR4REC1 v1.0, 2026-11-15; archive holds the prereg + 22 amendments, the D2 note, the 11-05/05b/05c/11-15/11-15b decisions, CQ2, CW1, FN6, CFG740/800/816, the kill-line note, the scorers) |
| scorer | cfg816_r.py; step G14; input pairs_dr4.csv; output cfg816_r_dr4_results.json |
| needs | data: as P9; owner: GO G14 present |
| crispness | (a) yes (via R) (b) yes (G14) (c) yes (d) no: as P9 (R most probably UNDECIDED) |
| outcome words | As P9. |
| task | As P9; state that falsifier 1 beyond ~37 kAU and falsifier 2 were not scored (N7 fixed line). Who: chain G14 / O15. Done when: RESULT R block + N7 line. |

### S7

| field | value |
|---|---|
| predicted | G018: binned gamma_v(s) rising from about 1.06 (1-3 kAU) to 1.10-1.11 (20-30 kAU); 'Newton kills the field half'. |
| kill / label rule | Its own text (uses 'confirm'); no scorer of its own. |
| theory | September equilibrium identification (mu_2 EFE bracket). |
| status today | **IN FORCE (row or information, no verdict weight)**: 11-15b Q7: information row; one sentence on what the pooled gamma-hat shows against its level band; 'A fail of an earlier identification is recorded as a fail' (closes C9). |
| registered | glm53_push/G018_dr4_binned_prediction.py; first commit 0dbe430d33 2026-09-13; DOI: 10.5281/zenodo.24248715 (DR4REC1 v1.0, 2026-11-15; archive holds the prereg + 22 amendments, the D2 note, the 11-05/05b/05c/11-15/11-15b decisions, CQ2, CW1, FN6, CFG740/800/816, the kill-line note, the scorers) |
| scorer | none (dr4_scorer.py is not run, Q7); step none on the release path (by hand in RESULT); input headline gamma-hat; output one sentence in RESULT_2026-12-02.md |
| needs | data: O9 gamma-hat; owner: none beyond the chain |
| crispness | (a) partly: level band frozen; binned statistic not computed by the pipeline (b) no (c) yes (Q7) (d) not stated; the period-separation part is 'not evaluated' by Q7 |
| outcome words | One sentence; a Newtonian pooled gamma-hat is recorded as a fail of this identification; never 'confirmed'. |
| task | Write the Q7 sentence. Who: lead after O15. Done when: RESULT information-row sentence. |

### S8

| field | value |
|---|---|
| predicted | Falsifier matrix row 1 'the DR4 ridge' (G088/G165, Z03 re-register): plateau in [1.047, 1.11] at 10-30 kAU; P-s excess +18.4 % at 30.7 sigma; break at 7.4 kAU. Row also quotes Arm B killed at >= 1.129 (corrected to 1.084 by A12 a week earlier). |
| kill / label rule | Kill: Newtonian level AND Newtonian P-s ridge (matrix row 1). |
| theory | September deepseek identification. |
| status today | **IN FORCE (row or information, no verdict weight)**: 11-15b Q7 (information row; dr4_scorer.py not run). |
| registered | deepseek_push/FALSIFIER_MATRIX.md row 1; first commit 14a237c04d 2026-09-16 (Z03 8caa817d08 2026-09-16, per DR4MAP); DOI: 10.5281/zenodo.24248715 (DR4REC1 v1.0, 2026-11-15; archive holds the prereg + 22 amendments, the D2 note, the 11-05/05b/05c/11-15/11-15b decisions, CQ2, CW1, FN6, CFG740/800/816, the kill-line note, the scorers) |
| scorer | deepseek_push/dr4_scorer.py (0a2bffa908) exists but is NOT run (Q7); step none on the release path (by hand); input headline gamma-hat; output one sentence in RESULT |
| needs | data: O9 gamma-hat; owner: none |
| crispness | (a) yes (level band); P-s ridge part has no input from the frozen pipeline (b) no (c) yes (d) not stated; the ridge part cannot be evaluated from a pooled number |
| outcome words | One sentence against the band; period-separation part 'not evaluated'; a fail recorded as a fail. |
| task | Write the Q7 sentence. Who: lead. Done when: RESULT line. |

### S9

| field | value |
|---|---|
| predicted | Matrix row 13, footing K1: the DR4 ridge at the RAR scale kills a0_DE-alone. |
| kill / label rule | Rests on row 1 (contact log 09-25: K3's reference scale an artefact). |
| theory | deepseek identification. |
| status today | **STALE-UNRESOLVED**: 11-15b Q7 names matrix row 1, G018 and E6/E7 only; row 13 is not named in Q7 or any later decision found. |
| registered | deepseek_push/FALSIFIER_MATRIX.md row 13 (G190); first commit 14a237c04d 2026-09-16 (matrix file); DOI: 10.5281/zenodo.24248715 (DR4REC1 v1.0, 2026-11-15; archive holds the prereg + 22 amendments, the D2 note, the 11-05/05b/05c/11-15/11-15b decisions, CQ2, CW1, FN6, CFG740/800/816, the kill-line note, the scorers) |
| scorer | none (G190 has no script, per DR4MAP); step none on the release path; input -; output - |
| needs | data: -; owner: - |
| crispness | (a) no (b) no (c) no: not placed by Q7 (d) no |
| outcome words | Undefined on record; by analogy to Q7 it would be an information row (not decided). |
| task | Ask whether row 13 rides with row 1 under Q7 (information) or is retired; until then mention it beside row 1. Who: owner / lead. Done when: a dated line places it. |

### S10

| field | value |
|---|---|
| predicted | deepseek PREDICTIONS E6/E7: gamma_v rising 1.002 -> 1.047 to 30 kAU; 7.4 kAU break. |
| kill / label rule | None of its own; scored only by dr4_scorer.py rows. |
| theory | deepseek identification. |
| status today | **NOT A REGISTRATION**: Its own record (G026 output: must not be represented as registered; scorecard section 7, per DR4MAP). Two readings: 11-15b Q7 lists 'E6 / E7' among the information rows to be given one sentence. |
| registered | deepseek_push/PREDICTIONS.md; first commit 1e8bc9b34b 2026-09-14; DOI: 10.5281/zenodo.24248715 (DR4REC1 v1.0, 2026-11-15; archive holds the prereg + 22 amendments, the D2 note, the 11-05/05b/05c/11-15/11-15b decisions, CQ2, CW1, FN6, CFG740/800/816, the kill-line note, the scorers) (file is inside the archive) |
| scorer | none run (dr4_scorer.py not run); step none on the release path; input -; output one sentence (Q7) |
| needs | data: O9 gamma-hat; owner: none |
| crispness | (a) no (b) no (c) yes (Q7) (d) no |
| outcome words | Q7 sentence; never 'registered', never 'confirmed'. |
| task | Include in the Q7 sentence, stating it is not a registration by its own record. Who: lead. Done when: RESULT line. |

### S11

| field | value |
|---|---|
| predicted | KT20: filter suppresses the boost below 5-8 kAU, equals plain QUMOND above about 15 kAU ('PREDICTION, nothing graded'). |
| kill / label rule | None graded. |
| theory | KT17 filter. |
| status today | **IN FORCE (row or information, no verdict weight)**: CW1 (11-04) says KT20/KT21 carried the CZ1 defect (DR4MAP S11); no later decision. |
| registered | rebuild_2026_10_22/KT20_filter_wide_binaries/; first commit 94562be676 2026-11-03; DOI: 10.5281/zenodo.24248715 (DR4REC1 v1.0, 2026-11-15; archive holds the prereg + 22 amendments, the D2 note, the 11-05/05b/05c/11-15/11-15b decisions, CQ2, CW1, FN6, CFG740/800/816, the kill-line note, the scorers) |
| scorer | none; step none on the release path; input -; output - |
| needs | data: -; owner: - |
| crispness | (a) no (nothing graded) (b) no (c) yes (d) no |
| outcome words | Information only, with the CZ1 defect noted. |
| task | None on the day; at most one information sentence. Who: lead. Done when: - |

### S12

| field | value |
|---|---|
| predicted | gemini38: 1.116-1.135 at 20 kAU. |
| kill / label rule | None. |
| theory | Quarantined 'fried chicken' exercise. |
| status today | **NOT A REGISTRATION**: Owner quarantine of that exercise (DR4MAP S12). |
| registered | gemini38_flash_push/*REPORT.md; first commit not checked; DOI: no DOI (not in the DR4REC1 archive manifest) |
| scorer | none; step none on the release path; input -; output - |
| needs | data: -; owner: - |
| crispness | (a) no (b) no (c) yes (d) no |
| outcome words | Not mentioned as a prediction. |
| task | None. Who: -. Done when: - |

### W1

| field | value |
|---|---|
| predicted | Not a prediction: the binding error term. sigma_sys(b) = max(0.020, 1/2 x full spread over R_chance < 0.001, 3-20 kAU and the NSS-off entry), the NSS-off entry being the K = 50 seed mean gamma-hat_0 + Delta-bar (11-05c). DR3 code path: under the seed mean DR3's sigma_sys(b) falls to the 0.020 floor on both footings (11-05c header). |
| kill / label rule | Gate: sigma_sys(b) >= 0.048 canonical / 0.058 alt -> UNDECIDED_GATE. D7 N4.2 (shift < 1 sigma_fit passes) applied to Delta-bar. Single-seed value reported beside, no weight. RUWE < 1.2 rung information only (O12r, Q5). |
| theory | Scoring rule for S1/S2. |
| status today | **IN FORCE (headline for the adopted theory)**: 11-05c (filed 2026-11-08); 11-15b Q1 (wire it), Q2 (extract-fallback for uncovered rung pairs), Q5 (three rungs); wired by DP8 (cdd71a3246, 2026-11-15; dp8_checks.json q1_launcher_check PASS). |
| registered | prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-05c_DR4_SEED_MEAN_NSS_OFF.md; prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-15b_DR4_OPEN_GAPS.md; first commit a35171230f 2026-11-08 (11-05c); 1f4c1a1ac1 2026-11-15 (11-15b); DOI: 10.5281/zenodo.24248715 (DR4REC1 v1.0, 2026-11-15; archive holds the prereg + 22 amendments, the D2 note, the 11-05/05b/05c/11-15/11-15b decisions, CQ2, CW1, FN6, CFG740/800/816, the kill-line note, the scorers) |
| scorer | DP8 dp8_seed_mean_release.py (fed88194de) over DP7 dp7_seed_mean.py (2d7c825b0a); dp3_sigma_sys.py --nss-off-seed-mean; step G11 (rung), G11S (sweep), O12 (sigma_sys), O12r (RUWE info); input manifest_dr4.json, neighbours manifest, wide_binaries_dr4.csv, nss_off_rung_dr4.csv; output G11S_seed_mean/dp7_dr4.json, nss_off_fallback_counts.out, sigma_sys_dr4.json, sigma_sys_dr4_ruwe_info.json |
| needs | data: G8 primary, G10 manifest, G11 rung (DP1 dr3_check.json verdict REPRODUCED); owner: GO G10, G11, G11S present |
| crispness | (a) yes (b) yes (G11S/O12; O12 stops 'NEEDS OWNER' rather than fall back) (c) yes: the no-fallback cases are decided (11-24, 12-01) (d) DP2: whether DR4 decides anything 'hinges on this one term' (11-05c section 2): P(decisive) 0.80 at 0.020 vs 0.12-0.40 at 0.0375 |
| outcome words | Not a label itself; it sets UNDECIDED_GATE or the row edges. Fallback counts reported: '<n> rung pairs reached cut 13 with no cone and took the extract fallback; it flagged <f>'. |
| task | Run G11, G11S, O12, O12r; report (b)'s three entries, Delta-bar with SE and K, the single-seed shift and the (b) it would give, the RUWE info, the fallback counts. Who: release-day chain. Done when: sigma_sys_dr4.json and nss_off_fallback_counts.out committed; RESULT sigma block filled. |

### W2

| field | value |
|---|---|
| predicted | Not a prediction: the no-fallback label rule. If the seed-mean entry (11-24) or the NSS-off rung itself (12-01) is not available, sigma_sys(b) is not computed with any substitute; the D2-row word for v3s and form B is UNDECIDED on each footing; gamma-hat and sigma_fit are still reported. |
| kill / label rule | 'UNDECIDED here means the registered error could not be measured. It is not survival, not exclusion' (11-24 section 2; 12-01 section 2). On the 12-01 path any sigma_sys the wrapper computes without the rung is printed as 'computed without the NSS-off rung: not sigma_sys(b), no verdict weight (decision 2026-12-01)' and the outcome-map word is replaced by UNDECIDED in the same sentence. Finishing late with registered settings is not a departure. |
| theory | Scoring rule for S1/S2. |
| status today | **IN FORCE (headline for the adopted theory)**: 11-24 ('Undecided, no fallback'); 12-01 ('Yes, do both'). The wrapper is not changed by either (last wrapper commit cdd71a3246 2026-11-15); 12-01 is applied in the report by hand. |
| registered | prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-24_DR4_SEED_MEAN_FALLBACK.md; prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-01_DR4_NSS_OFF_RUNG_NOT_BUILT.md; first commit 824023a706 2026-11-24 (its own text says 'NOT committed' under the freeze; git shows it committed that day); 301e39af01 2026-12-01; DOI: 10.5281/zenodo.24517096 (DR4REC1 v1.1, 2026-11-24; adds the 11-24 no-fallback decision) (11-24); 10.5281/zenodo.24540577 (DR4OC1 v1.0, 2026-11-25; archive holds DR4BR1, the 11-24 and 11-24b decisions, MWB1) (11-24, in archive); 12-01: no DOI found |
| scorer | wrapper stops at G11S/O12 with exit 7 'NEEDS OWNER' (11-24 case); on the 12-01 path the wrapper continues and the replacement is by hand in RESULT; step G11/G11S/O12 then report; input nss_off_status.txt, G11S output; output RESULT wording |
| needs | data: -; owner: none (rule is decided) |
| crispness | (a) yes (b) partly: the 11-24 stop is in the wrapper; the 12-01 replacement is a by-hand report rule (c) yes (d) n/a (label rule); DP1 REPRODUCED on DR3, so 12-01's path 'is not expected' |
| outcome words | UNDECIDED on each footing (registered error not measurable); never survival or exclusion. |
| task | If G11 or G11S fails, apply this wording; if the sweep finishes later, resume with the same settings and let the label follow the frozen rows. Who: lead (report) / chain (resume). Done when: RESULT states which path applied. |

### W3

| field | value |
|---|---|
| predicted | Not a prediction: the stopped-chain rule (11-28 D3). While the wrapper is stopped at G11S/O12 for the missing seed-mean entry: O15 not run, word UNDECIDED; by hand with the wrapper's own command lines: the per-star file and pair table, G14 (only with GO G14 and a free slot), O16 sepbins on the primary and on the NSS-off rung catalogue, and branch naming by dr4lp1_name_stopped.py (a branch named only if every label the missing term allows gives the same branch). |
| kill / label rule | 'A branch is named only if every such label gives the same branch.' Otherwise 'not nameable while the error term is missing'. Each by-hand run recorded under Departures as 'run outside the wrapper, decision 2026-11-28'. sha256 of pair table and both sepbins files recorded before any resume. |
| theory | Reporting rule for S1, P9, W4. |
| status today | **IN FORCE (row or information, no verdict weight)**: 11-28 decision D3 ('Accept all (a)', then 'Yes, as written'). |
| registered | prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-28_DR4_LAST_PREDATA_ITEMS.md section 3 (lines 60-104); closure_2026_11_28/DR4LP1_last_predata_items/dr4lp1_name_stopped.py; first commit d54789322f 2026-11-28 (decision); d6be873447 2026-11-28 (script); DOI: 10.5281/zenodo.24640777 (DR4OC1 v1.1; publish_v1_1_2026-11-28.out; README table dates it 2026-11-29; holds the 11-28 decision and dr4lp1_name_stopped.py) |
| scorer | closure_2026_11_28/DR4LP1_last_predata_items/dr4lp1_name_stopped.py (imports dr4_outcome_map.py and dr4br1_name.py unchanged); step none on the release path (by hand, only if the chain stops at G11S/O12); input pipeline_dr4.log, sepbins_dr4.json, sepbins_nssoff_dr4.json, --nssoff-gamma; output its --json-out file (name not fixed by the record) |
| needs | data: primary catalogue, stage-A extract, pipeline log, NSS-off rung; owner: GO G14 for the R step (present) |
| crispness | (a) yes (b) no (by hand by design) (c) yes (d) DR3 code path (non-scoring): names BM on canonical and none on alt for every allowed label (dr4lp1_name_stopped_selftest.out) |
| outcome words | Word stays UNDECIDED; a branch name or 'not nameable while the error term is missing'; both namings reported if the sweep later finishes, the frozen-label one being the record's. |
| task | Only if the chain stops at G11S/O12: run the four by-hand steps and log Departures. Who: lead, by hand. Done when: Departures lines + naming output committed, or 'not needed: chain did not stop'. |

### W4

| field | value |
|---|---|
| predicted | DR4BR1 outcome-complete branch registry, per footing: BN = form B / v3s Newtonian (flat r_b); BS = the chain's law at xi-hat (up to 1.0725 / 1.0900; r_b near 0 below ~2 xi-hat, rising beyond; s_1/2 = 2.2-2.4 xi-hat; xi-hat >= Solar-System floor); BM = no theory (the record's gap); BL = bare a0 law with Galactic field, gamma-hat 1.1875-1.1950 canonical / 1.2375-1.2425 alt (A3(d)), r_b non-zero at 2-5 kAU, mass split sign per C-M, with a registered Solar-System liability (fails Cassini by 4-5x). X0 = no physics claim (guard, sub-Newton, gate), except A2's guard-zone BL naming. |
| kill / label rule | Profile rule on Amendment 14(c)'s r_b with three templates and one free additive constant \|c\| <= 0.05 (A3(b)); order BS, then BN, then BL (A3(a)); preferred = chi^2 lower by >= 9; rejected p < 0.0027 -> that branch dead on that footing; gamma-hat's frozen label must be compatible (A3(c)) else 'gamma-hat / profile split'; BS/BL from the profile only if the NSS-off rung leaves r_b at 20-30 kAU within 1 sigma_b, else 'contamination-limited'. Anti-hedging rule: a branch counts only through its follow-on predictions. |
| theory | BN form B (adopted); BS derivation chain; BL bare law (Arm A reading); BM none. |
| status today | **IN FORCE (row or information, no verdict weight)**: Owner 'yes' 2026-11-25; criteria 30024796f4, A1 0bca579941, A2 09f7274a4e, A3 701125f90a. 'Form B stays the only headline; a branch name is never a verdict and never a success' (README lines 4-6). |
| registered | closure_2026_11_25/DR4BR1_outcome_branch_registry/ (FROZEN_CRITERIA.md, AMENDMENT_A1-A3.md, README.md, TEMPLATES_SHA256.txt, dr4br1_name.py); first commit 30024796f4 2026-11-25 (criteria); 55204df676 2026-11-25 (dr4br1_name.py); 701125f90a 2026-11-25 (A3); DOI: 10.5281/zenodo.24540577 (DR4OC1 v1.0, 2026-11-25; archive holds DR4BR1, the 11-24 and 11-24b decisions, MWB1); 10.5281/zenodo.24640777 (DR4OC1 v1.1; publish_v1_1_2026-11-28.out; README table dates it 2026-11-29; holds the 11-28 decision and dr4lp1_name_stopped.py) (carries v1.0's files); 10.5281/zenodo.24641587 (DR4OC1 v1.2; publish_v1_2_2026-11-28.out; README table dates it 2026-11-29; holds LFL1 and the 11-28b decision) |
| scorer | closure_2026_11_25/DR4BR1_outcome_branch_registry/dr4br1_name.py (self-test PASS; refuses an unpinned template file); step none on the release path: README 'On release day (after O15 / O16)' is a by-hand step; the wrapper's O16 runs sepbins on the primary only, and nothing in the wrapper runs sepbins on the NSS-off rung or dr4br1_name.py; input outcome_map_dr4.json, sepbins_dr4.json, sepbins_nssoff_dr4.json, --nssoff-gamma canonical=G,alt=G; output console / its output (name not fixed by the README) |
| needs | data: O15 outcome JSON, O16 sepbins_dr4.json, a by-hand dp8_sepbins.py run on nss_off_rung_dr4.csv, the rung's gamma-hat; owner: none extra (offline) |
| crispness | (a) yes (criteria + A1-A3) (b) no: script exists but no wrapper step (c) yes (d) partly, on its own numbers (README lines 29-35): at N ~8,000 canonical, bare law named BL in 172/200 draws, Newton named BN in 50/200, chain floor BS in 20/200; 'at DR4's size the profile can catch the bare law and mostly cannot separate form B from the chain'. K4 FAILS as frozen at N 30,000 canonical (177 / 179 of 200 vs bar 180) |
| outcome words | BN / BS / BM / BL / unresolved / X0; 'branch BL named in the guard zone (no verdict)'; 'gamma-hat / profile split'; 'contamination-limited'. Never a success; a branch whose template is rejected is dead on that footing. |
| task | After O15/O16: run dp8_sepbins.py on the NSS-off rung catalogue, then dr4br1_name.py with both sepbins files and the rung gamma-hat; report per footing. Who: separate by-hand step by the lead (not in the wrapper). Done when: sepbins_nssoff_dr4.json and the naming output committed; RESULT names a branch or 'unresolved' per footing. |

### W5

| field | value |
|---|---|
| predicted | Amendment 14(c) separation-resolved statistic: r_b per s_proj bin [2, 3, 5, 7, 10, 15, 20, 30] kAU against the frozen Newtonian model population, bootstrap errors; xi-hat read conditional on the chain's law. Forecast sigma(ln xi) 0.20 (canonical) / 0.15-0.16 (alt) at xi <= 0.04 pc, N 30,000, statistical only. |
| kill / label rule | A measurement, not a verdict statistic (A14(c)); report-only after the label steps (11-15b Q8); 'cannot change a label'. |
| theory | Derivation chain (xi); input to W4. |
| status today | **IN FORCE (row or information, no verdict weight)**: 11-15b Q8 (closes C12); wired at O16 by DP8 (dp8_checks.json q8_code_path_check PASS). |
| registered | prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md Amendment 14(c) (lines 1441-1464); first commit 30f4cce9f5 2026-09-28 (A14, per DR4MAP); XR22 661ea3cffe 2026-09-27; dp8_sepbins.py fed88194de 2026-11-15; DOI: 10.5281/zenodo.24248715 (DR4REC1 v1.0, 2026-11-15; archive holds the prereg + 22 amendments, the D2 note, the 11-05/05b/05c/11-15/11-15b decisions, CQ2, CW1, FN6, CFG740/800/816, the kill-line note, the scorers) |
| scorer | dr4_push_2026_11_05/DP8_release_path_wiring/dp8_sepbins.py; step O16; input wide_binaries_dr4.csv; output sepbins_dr4.json, O16_sepbins.out, sepbins_status.txt |
| needs | data: G8 primary; owner: none (offline) |
| crispness | (a) yes (definition) (b) yes (O16) (c) yes (d) A14(c) forecast above is at N 30,000; A14(e): a flat r_b only bounds xi from below; at N ~8,000 DR4BR1 says the profile mostly cannot separate Newton from the chain floor (chi^2 separation 5.4 noise-free) |
| outcome words | 'RUN, report-only, r_b table' or 'NOT RUN, reason'. |
| task | Run O16; quote sepbins_status.txt and the r_b table. Who: release-day chain O16. Done when: sepbins_dr4.json committed; RESULT line. |

### W6

| field | value |
|---|---|
| predicted | CQB1: CQ2's screening margin under the adopted Pi^6 blend: min Sigma/b 6.38e4 canonical / 4.90e4 alt (3.00e4 / 2.34e4 after the independent-estimate factor); CQ2's numbers unchanged. |
| kill / label rule | Label: MARGIN HOLDS, UNCHANGED on both footings (pre-data). |
| theory | v3s under the Pi^6 blend (adopted 11-07). |
| status today | **IN FORCE (row or information, no verdict weight)**: Commissioned by 11-15b Q6; result committed 48e4deb1b3 2026-11-15. |
| registered | closure_2026_11_15/CQB1_cq2_under_blend/RESULT.md; first commit 37f878538f 2026-11-15 (criteria); 48e4deb1b3 2026-11-15 (result); DOI: 10.5281/zenodo.24248715 (DR4REC1 v1.0, 2026-11-15; archive holds the prereg + 22 amendments, the D2 note, the 11-05/05b/05c/11-15/11-15b decisions, CQ2, CW1, FN6, CFG740/800/816, the kill-line note, the scorers) |
| scorer | none needed on DR4 (a pre-data check); step none on the release path; input -; output - |
| needs | data: none; owner: none |
| crispness | (a) yes (b) n/a (c) yes (d) n/a (done before the data) |
| outcome words | Already labelled MARGIN HOLDS, UNCHANGED; cited beside S1. |
| task | Cite CQB1 beside the headline (closes DR4MAP section 6 first item). Who: lead (RESULT text). Done when: RESULT cites it. |

### W7

| field | value |
|---|---|
| predicted | VET1 information-only vetoes on the G8 catalogue: rows P, V1 (ESA spurious-signal), V2c, V2 (RV jitter: rv_nb_transits >= 10 and rv_renormalised_gof > 4 and rv_chisq_pvalue <= 0.01, all from gaiadr4.all_source_rvs per the 12-02 note), V12; shifts in sigma_fit of the reference. |
| kill / label rule | Section 5: 'Consistent with contamination' if a veto lowers gamma-hat by >= 2 sigma_fit; 'No contamination signal from this veto' if \|shift\| < 2 sigma_fit; 'Veto raises gamma-hat' (>= +2 sigma_fit) an anomaly of the veto; < 1,000 pairs or a failed fit -> NOT EVALUABLE; K1-K3 or twin failing -> NOT READY. No verdict weight for any theory. |
| theory | None (contamination diagnostics beside the headline). |
| status today | **IN FORCE (row or information, no verdict weight)**: Owner 'Yes, freeze them' 2026-12-01; criteria e37316fb95 2026-12-01; code and DR3 checks 3c1ed5bcc8 2026-12-02 (K1, K3 pass, twins bite, K2 NOT RUN, V1 NEEDS OWNER). |
| registered | closure_2026_12_01/VET1_dr4_information_vetoes/FROZEN_CRITERIA.md; NOTE_2026-12-02_RV_PVALUE_COLUMN.md; RESULT.md; first commit e37316fb95 2026-12-01 (criteria); 3c1ed5bcc8 2026-12-02 (code, RESULT); DOI: no DOI found |
| scorer | closure_2026_12_01/VET1_dr4_information_vetoes/vet1_rows.py; vet1_fetch.py (refuses without GO VET1 and --owner-go-recorded); step none on the release path (after G8, by hand; 'Not part of the wrapper'); input wide_binaries_dr4.csv; per-star columns fetched by source_id; output not fixed in the criteria |
| needs | data: G8 primary catalogue; DR3 RV columns for K2; owner: GO VET1 DR3 (for K2) ABSENT; GO VET1 (DR4 per-star fetch) ABSENT; V1 reading (R0-R4) NEEDS OWNER |
| crispness | (a) partly: yes for V2; V1 not fixed (NEEDS OWNER). Two readings: FROZEN_CRITERIA section 2 says a continuous statistic with no documented recommendation makes V1 NOT EVALUABLE, while RESULT reads ESA's 'preliminary' example cuts as needing an owner choice (b) no (separate lane by design) (c) no: two GO lines and the V1 reading are absent (d) n/a (information rows) |
| outcome words | The section 5 words above; never a verdict; if a VET1 row disagrees with the headline both are stated in the same sentence and the headline stands. |
| task | Owner: GO VET1 DR3 then K2; decide V1's reading (or NOT EVALUABLE); GO VET1 after G8; then run vet1_rows.py on DR4. Who: separate lane (VET1) + owner. Done when: K2 recorded; VET1 rows printed per footing or declared NOT READY / NOT EVALUABLE. |

### W8

| field | value |
|---|---|
| predicted | Amendment 18 seed sensitivity: sigma_build = SD of gamma-hat over K_G >= 50 G-only builds (reported only; enters sigma_sys(g2) per A3 via sqrt(0.020^2 + sigma_build^2)); label 'seed-sensitive' if the primary gamma-hat lies within max(sigma_build, 0.3 sigma_fit) of any in-force edge in edge_table_dr4.json; 'NOT APPLICABLE (K < 10)' below 10 builds. |
| kill / label rule | Label added, never substituted (A18(e)). |
| theory | Reporting rule for every gamma-hat row. |
| status today | **IN FORCE (row or information, no verdict weight)**: A18 (2026-09-30); D7 N9 (G10 uses extract-builder). |
| registered | prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md Amendment 18 (lines 1673-1726); prep_2026/gaia_dr4_prep/dr4_ready_1/edge_table_dr4.json, seed_label.py, seed_sets_dr4.json; first commit 676cbbec2c 2026-09-30 (edge table, seed_label.py); DOI: 10.5281/zenodo.24248715 (DR4REC1 v1.0, 2026-11-15; archive holds the prereg + 22 amendments, the D2 note, the 11-05/05b/05c/11-15/11-15b decisions, CQ2, CW1, FN6, CFG740/800/816, the kill-line note, the scorers) |
| scorer | seed_sweep.py --mode g-only --K 50 ... ; seed_label.py --evaluate; step G10; input manifest_dr4.json (seed_sweep passes manifest None to the driver: runbook O8 open note); output seed_sweep_manifest_dr4_g50.json, G10_seed_label.out |
| needs | data: G4-G8 products; owner: GO G10 present (line 34) |
| crispness | (a) yes (b) yes (G10) (c) yes (runbook O8 notes manifest column joins do not apply in G10; matters only if DR4 moves ruwe/ipd/RV out of gaia_source; the 12-02 VET1 note shows rv_chisq_pvalue is only in all_source_rvs, not checked whether the sweep needs it) (d) A18(f): on DR3 sigma_build 0.3-0.44 sigma_fit; nothing measured at DR4's N |
| outcome words | 'seed-sensitive' with builds on each side of the edge, or no label; 'NOT APPLICABLE (K < 10)'. |
| task | Run G10; quote sigma_build and the label. A18(c)'s confirmation sweep (K_F 3-10 full rebuilds) and fit-only control: not found as wrapper steps (not determined whether seed_sweep.py runs them). Who: chain G10. Done when: G10_seed_label.out committed; RESULT line. |

### W9

| field | value |
|---|---|
| predicted | Not a prediction: cut-12 placement on DR4. A17_primary counts 16 tables: the six A17 tables plus nss_acceleration_astro_supp, nss_multiple_orbits_supp, nss_two_body_orbit_supp, nss_resolved_pair_supp, bh_two_body_orbit, rvs_two_body_orbit, resolved_pair_orbit, rv_combined_orbital_solutions, rv_constrained_multiple_systems, rv_constrained_single_systems. Reported, never substituted: V17a (own-pair linear entries also reject), V17b (no resolved-pair tables), A17_six_tables (the six only, with A17(b)'s exemption). |
| kill / label rule | A17(a)-(c); 12-02 'Option 2'; 12-02b 'A, every table'. Stated against interest in the 12-02 decision section 3: a stricter screen tends to move gamma-hat toward 1.000, the sealed v3s / form B prediction. |
| theory | Sample definition for every gamma-hat row. |
| status today | **IN FORCE (row or information, no verdict weight)**: Amendment 17 (2026-09-29); owner 2026-12-02 ('Option 2', c7dbee4ca4) and 2026-12-02b ('A, every table', 04d686d58b). rvs_two_body_orbit counted as an owner amendment of A17's list (12-02b section 2). vari_eclipsing_binary and vari_compact_companion not counted (frozen list) but 'open to the owner until any cut-12 id file is opened'; nearest_stars_dynamics not counted by the rule. The own-pair exemption for nss_resolved_pair_supp is 'the session's reading'. |
| registered | prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md Amendment 17 (lines 1618-1671); prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-02_DR4_CUT12_RELEASE_TABLES.md; prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-02b_DR4_CUT12_ADDENDUM.md; dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/manifest_dr4.json (cut12_nss, _g1_corrections_2026_12_02); first commit A17 per DR4MAP 2026-09-29; c7dbee4ca4 2026-12-02 (12-02; the 12-02b file cites it as 3acb8e590d, a commit that exists but is on no branch); 04d686d58b 2026-12-02 (12-02b); manifest_dr4.json is untracked; DOI: 10.5281/zenodo.24248715 (DR4REC1 v1.0, 2026-11-15; archive holds the prereg + 22 amendments, the D2 note, the 11-05/05b/05c/11-15/11-15b decisions, CQ2, CW1, FN6, CFG740/800/816, the kill-line note, the scorers) (A17 only); 12-02 / 12-02b: no DOI |
| scorer | DP5 fetch_nss_dr4.py (G5); prep_2026/gaia_dr4_prep/dr4_ready_1/cut12_nss_union.py run_a17 via DP6 dp6_with_a17.py; step G5, then G6/G8/G10/G11/G11S; input manifest_dr4.json; output NSS id files, G6_a17.json / G8_a17.json (A17(c) diagnostic) |
| needs | data: G3 extract ids; owner: GO G5 present, but its text names 'the 6 Amendment 17 counted nss_* tables'; whether it covers the 10 added tables and the three diagnostic tables is not determined |
| crispness | (a) yes (b) yes (c) no: vari_* placement open; GO G5 scope; SELECT DISTINCT solution_type check on nss_resolved_pair(_supp) required before any id file is opened (12-02 section 4; audit R3); own-pair entries in nss_resolved_pair_supp go to the owner before any label is read (12-02b section 3) (d) n/a |
| outcome words | gamma-hat per reading printed: A17_primary (binding), V17a, V17b, A17_six_tables (information); A17(c) diagnostic counts flagged if nonzero. |
| task | Before any cut-12 id file is opened: owner answers on vari_* (or the default stands), confirm GO G5 scope, run SELECT DISTINCT solution_type and match the recorded strings; then G5 and the A17(c) report. Who: release-day session + owner. Done when: manifest records the checks; G6/G8_a17.json committed; RESULT prints all four readings. |

### W10

| field | value |
|---|---|
| predicted | Not a prediction: reported sample variants, never substituted: A15(c) all_source base (difference > sigma_fit reported as a systematic); A16(a) ap_* (or gaia_source.ag) extinction for cut 9; A16(b) orbit-aware cut 13 (`--cut13 cones-orbit`); CFG825 variant catalogue for R (D7 N5, information); A16(b) optional neighbour tables not searched, counts recorded (Q10). |
| kill / label rule | Each reported beside the primary; never used to choose (A15(e), A16(b)). |
| theory | Sample definition. |
| status today | **IN FORCE (row or information, no verdict weight)**: A15, A16, D7 N5, 11-15b Q10. |
| registered | prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md Amendments 15 (lines 1527-1590) and 16 (lines 1592-1615); first commit 2026-09-28 / 2026-09-29 (A15, A16; per DR4MAP); build_variant_catalogue.py 3cdf7e065a 2026-10-18; DOI: 10.5281/zenodo.24248715 (DR4REC1 v1.0, 2026-11-15; archive holds the prereg + 22 amendments, the D2 note, the 11-05/05b/05c/11-15/11-15b decisions, CQ2, CW1, FN6, CFG740/800/816, the kill-line note, the scorers) |
| scorer | runbook section 1 (lines 70-71) lists the variants; grep of dr4_release_day.sh finds no command for cones-orbit, allsource_15c, the ap_* route or build_variant_catalogue.py (the last is only hash-pinned, line 65); step none on the release path; input -; output - |
| needs | data: G3-G8 products; owner: not determined whether the variant builds need extra archive GO lines |
| crispness | (a) yes (b) no (c) no: A16(b) counts are null in manifest_dr4.json (PENDING, TAP 429) and must be filled before any cut-13 data file is opened (audit R4; one key is ambiguous); cut-9 variant names A_G not A_V (audit R6) (d) n/a |
| outcome words | 'reported variant'; a difference larger than sigma_fit is a reported systematic. |
| task | Fill the three A16(b) counts before G7 data are opened; state the cut-9 variant quantity; run the variants by hand after G8 or record each as not run. Who: release-day session (by hand). Done when: manifest counts non-null; RESULT lists each variant as run or not run. |

### W11

| field | value |
|---|---|
| predicted | Wide-binary orbit shape: mean cos^2 gamma raised by 0.012-0.019 beyond 2 kAU. |
| kill / label rule | None; the lane's own verdict 'NOT SEPARABLE in practice'. |
| theory | September exploratory hunt (unscreened law with Galactic field). |
| status today | **NOT A REGISTRATION**: DR4OC1 v1.1 addendum section 4 lists it among 'rows of other theory versions, listed so that none can be claimed later'; 'None of these is form B's, and none is scored for form B'. |
| registered | closure_2026_11_28/DR4LP1_last_predata_items/DR4OC1_v1_1_addendum_2026.tex (lines 181-182); the hunt lane's own file was not located; first commit not determined; DOI: 10.5281/zenodo.24640777 (DR4OC1 v1.1; publish_v1_1_2026-11-28.out; README table dates it 2026-11-29; holds the 11-28 decision and dr4lp1_name_stopped.py) (listed by name only); no DOI of its own |
| scorer | none; step none on the release path; input -; output - |
| needs | data: -; owner: - |
| crispness | (a) no (b) no (c) yes (d) no ('NOT SEPARABLE in practice') |
| outcome words | Not scored; listed so it cannot be claimed later. |
| task | None. Who: -. Done when: - |

### W12

| field | value |
|---|---|
| predicted | Oort-cloud comets and wide binaries moving together: a conditional joint EFE signature with Gaia DR4. |
| kill / label rule | Conditional; not on any DR4 scoring path. |
| theory | August MI/EFE programme (retired). |
| status today | **SUPERSEDED**: DR4OC1 v1.1 section 4: 'August, retired'; not scored for form B. |
| registered | opus_48_extended_research/papers/OORT_CLOUD_EFE_INSTRUMENT.md; first commit e32db65d12 2026-08-16; DOI: 10.5281/zenodo.21966646 (v1, 2026-08-16) |
| scorer | none; step none on the release path; input -; output - |
| needs | data: -; owner: - |
| crispness | (a) n/a: not checked (b) no (c) yes (d) no |
| outcome words | Not scored. |
| task | None. Who: -. Done when: - |

### W13

| field | value |
|---|---|
| predicted | The registered Arm A target under a local a0: a conditional 'charge meter' (target moves <= 0.006 at the nu0 floor, -0.004 to -0.093 canonical / -0.109 alt at the ceiling); EFE-present exact two-body solve. |
| kill / label rule | States it is a note 'about' the registration; 'the registration itself is untouched'. |
| theory | August local-a0 framework (MI/MG era). |
| status today | **STALE-UNRESOLVED**: No decision found that retires or keeps it; not listed in DR4OC1 v1.1 section 4; DR4MAP did not list it. |
| registered | opus_48_extended_research/papers/DR4_TARGET_UNDER_LOCAL_A0.md; first commit 107ff893ee 2026-08-14; DOI: 10.5281/zenodo.21937976 (v1, 2026-08-14) |
| scorer | none; step none on the release path; input -; output - |
| needs | data: -; owner: - |
| crispness | (a) no (conditional, no kill line read) (b) no (c) no: unplaced (d) no: 'DR4 therefore functions as a nu0-meter only conditionally' |
| outcome words | Undefined. |
| task | Place it (information or retired) in one dated line, or list it beside the DR4OC1 v1.1 section 4 rows. Who: lead / owner. Done when: dated placement. |

### W14

| field | value |
|---|---|
| predicted | July 'cubic separation law' Gaia DR4 pre-registration (v4) and its v6 branch withdrawal. |
| kill / label rule | Its own; branch withdrawn by v6. |
| theory | Cubic separation law (earlier theory version). |
| status today | **WITHDRAWN**: v6 (10.5281/zenodo.21744811) 'branch withdrawal + conditional demotion'; 11-28 decision section 7: the README's DR4 badge points to it rather than the pre-registration in force. |
| registered | opus_48_extended_research/papers/WB_CUBIC_GATE_LAW.zenodo.json (and its paper); first commit not checked; DOI: 10.5281/zenodo.21702746 (v4, 2026-07-30); 10.5281/zenodo.21744811 (v6, 2026-08-01); 10.5281/zenodo.21580093 (2026-07-25) |
| scorer | none; step none on the release path; input -; output - |
| needs | data: -; owner: - |
| crispness | (a) n/a (b) no (c) no (text): the committed README (HEAD, line 599) still badges 10.5281/zenodo.21702746 as the DR4 pre-registration; the working tree has an uncommitted change to that badge (d) no |
| outcome words | Not scored. |
| task | Commit the README badge fix (text only) when the owner allows. Who: lead / owner. Done when: README badge points to 10.5281/zenodo.24517096 or 24248715 in a commit. |

### W15

| field | value |
|---|---|
| predicted | NLX1 (2026-11-30) and L3K1 (2026-12-01) lanes print wide-binary boosts for candidate actions (NLX1: 3-26 % boost in its static limit). |
| kill / label rule | None. |
| theory | Candidate nonlocal metric (NLX1); l3-norm khronon (L3K1). |
| status today | **NOT A REGISTRATION**: Their own text: NLX1 RESULT line 185 'this is not a registered prediction'; L3K1 RESULT line 168 'Reported, not graded ... no DR4 file read or touched'. |
| registered | closure_2026_11_30/NLX1_nonlocal_metric_candidate/RESULT.md; closure_2026_12_01/L3K1_l3_norm_khronon/RESULT.md; first commit not checked; DOI: not checked |
| scorer | none; step none on the release path; input -; output - |
| needs | data: -; owner: - |
| crispness | (a) no (b) no (c) yes (d) no |
| outcome words | Not scored; both lanes pre-date the data but are not registrations, so any comparison with DR4 is labelled post hoc. |
| task | None; if compared to DR4, label post hoc. Who: -. Done when: - |

## 3. DR4MAP's 15 conflicts today

| id | status | closed by / still open because |
|---|---|---|
| C1 | CLOSED (headline clause) / STANDING RULING (gate question) | 11-15 decision closes 'which line is the headline' (the 11-05 rows). The first question (should the section 1.5 stability requirements gate an exclusion?) was not reopened: D2 A3 (2026-10-22) stands, requirements reported with no verdict weight (11-15 section 3; 11-15b section 4). Residual: Arm C / A21 rows still carry the stability condition in their own text; both are stated in one sentence if they disagree. |
| C2 | CLOSED | OWNER_DECISION_2026-11-15_DR4_FORM_B_READING.md. |
| C3 | CLOSED | 11-15b Q1 (wire the seed mean), Q2 (extract-fallback); wired by DP8 (wrapper commit cdd71a3246, 2026-11-15; dp8_checks.json PASS); no-fallback cases by 11-24 and 12-01. |
| C4 | CLOSED | 11-15b Q3: CFG816's own label quoted, the scorer's word beside it in the same sentence. |
| C5 | CLOSED | 11-15b Q4: one verdict line per footing; split has no headline. |
| C6 | CLOSED | 11-15b Q5: three D2 rungs; RUWE < 1.2 information (O12r). |
| C7 | CLOSED in choice, OPEN in execution | 11-15b Q10: not searched. But the Amendment 16(b) counts are still null in release_2026_12_02/manifest_dr4.json ('PENDING ... 429'), and nothing in the wrapper requires them before cut-13 data are opened (G1 audit R4). |
| C8 | CLOSED | 11-15b T3: anonymous; SKIP G2 recorded in OWNER_APPROVAL_DR4.md line 28. |
| C9 | CLOSED (except matrix row 13) | 11-15b Q7: information rows; dr4_scorer.py not run. Matrix row 13 (S9) is not named by Q7. |
| C10 | CLOSED for wide binaries; Milky Way family reopened | 11-15b Q9 (a), then 11-24b reverses it for CFG553 RM-v rows (Milky Way family, outside this inventory), 11-28b adds LFL1. |
| C11 | CLOSED | 11-05 D3 (a). |
| C12 | CLOSED | 11-15b Q8; O16 wired (dp8_checks.json q8_code_path_check PASS). |
| C13 | CLOSED | prep_2026/gaia_dr4_prep/NOTE_2026-11-15_PIPELINE_HASH.md (5f41ac8171). |
| C14 | PARTLY CLOSED | STANDING.md DR4 addendum committed 26776a56ba (2026-11-15). Still open: PAPER67 addendum listing CQ2 (owed per 11-05 section 4; 'the owner's act'); the committed README badge still points to the July cubic-law pre-registration (11-28 section 7), fixed only in the uncommitted working tree. |
| C15 | CLOSED | 11-05 D2 (a); scorer prints an 'information split'. |

## 4. Open items

- G3 base extract has failed on every loop attempt so far (release_day.log: 'STEP FAILED: G3 fetch_extract_dr4 (exit 1)' at 12:09, 12:26, 12:44, 13:02 UTC; loop 3 stopped by the >2 GB guard while VET1's DR3 run was live; the sixth start at 13:12 UTC had no result when read). The second-session note records ESA's anonymous queue answering HTTP 429. No DR4 data row exists in the repo. Every row above waits on this.
- Cut 12: vari_eclipsing_binary and vari_compact_companion are not counted under the frozen list, 'open to the owner until any cut-12 id file is opened' (12-02b section 2); the owner was asked and had not answered.
- Cut 12: GO G5 (OWNER_APPROVAL_DR4.md line 17) names 'the 6 Amendment 17 counted nss_* tables'; A17_primary now counts 16, and the three A17(c) diagnostic tables are now fetched (DP5 departure D1). Whether the existing GO covers them is not determined.
- Cut 12: SELECT DISTINCT solution_type on nss_resolved_pair and nss_resolved_pair_supp must match the recorded strings before any id file is opened (12-02 section 4; audit R3); the wrapper's G5 gate does not enforce it.
- Cut 12: any own-pair entry in nss_resolved_pair_supp goes to the owner before any label is read (12-02b section 3).
- Cut 13: the three Amendment 16(b) counts are null and one key is ambiguous (audit R4); neighbours_manifest_dr4.json does not exist yet.
- Cut 9 variant names gaia_source.ag (A_G), not A_V (audit R6); the quantity and conversion are to be stated before it is computed.
- source_id-to-HEALPix chunking assumption unconfirmed for DR4 (audit R7); one recorded check on the day suggested.
- Branch naming (W4) and the NSS-off-rung sepbins run are not wrapper steps; they are by-hand steps after O15/O16.
- Arm C / A21 stability requirements are evaluated by hand from the log (arm_c_rows.py does not evaluate them).
- Reported variants (A15(c), A16(a) ap_*, A16(b) orbit-aware, CFG825 variant catalogue) have no wrapper command; run by hand or record as not run.
- VET1: GO VET1 DR3 and GO VET1 absent; V1 reading NEEDS OWNER (two readings of the frozen criteria; see W7).
- Matrix row 13 (S9) and the August local-a0 note (W13) are unplaced.
- The RESULT_2026-12-02.md template (runbook section 3) has no line yet for the 12-01 replacement wording, the branch name, VET1 or the four cut-12 readings; the lead adds them by hand.
- Text: PAPER67 addendum citing CQ2; README DR4 badge (committed copy).

## 5. Found but not in the map

- W1 the 11-05c seed-mean entry of sigma_sys(b), as wired by 11-15b Q1/Q2/Q5 and DP8 (G11S, O12, O12r). The map knew 11-05c but marked it unwired (C3).
- W2 the no-fallback UNDECIDED rule (11-24) and its extension to an unbuilt rung (12-01).
- W3 the stopped-chain rule (11-28 D3) with dr4lp1_name_stopped.py.
- W4 the DR4BR1 outcome-complete branch registry (BN / BS / BM / BL), deposited as DR4OC1 v1.0-v1.2.
- W5 Amendment 14(c)'s xi measurement as its own release step (O16); the map folded it into P6 and C12.
- W6 CQB1 (CQ2 under the adopted blend: MARGIN HOLDS, UNCHANGED).
- W7 VET1 information-only contamination vetoes.
- W8 Amendment 18's seed-sensitivity label (the map listed A18 only as 'not counted as predictions').
- W9 cut-12 placement on DR4 (16 counted tables; four reported readings) from the 12-02 and 12-02b decisions.
- W10 the reported sample variants of A15/A16 and the CFG825 variant catalogue, none with a wrapper command.
- W11-W14 older rows found by name: wide-binary orbit shape (no DOI), Oort-cloud joint signature (21966646), the local-a0 note (21937976), the July cubic-law pre-registration (21702746 / 21744811).
- W15 NLX1 and L3K1 wide-binary numbers: not registrations by their own text.
- Not wide-binary rows, seen and left to the Milky Way family: 11-24b (CFG553 RM-v rows for form B), 11-25 (SB1 self-built curve), MWB1, LFL1 (11-28b), SPM1, SMF1, 11-28 D1 (escape speed information), D2 (clusters / tidal tails not scored), D4 (predicted halo information).

## 6. Could not determine

- Whether GO G5's wording covers the 10 release-added counted tables and the three diagnostic tables.
- The exact cause of each G3 failure (G3_fetch_extract.out is empty; only the second-session note mentions HTTP 429).
- Whether seed_sweep.py runs A18(c)'s confirmation sweep (K_F 3-10) and fit-only control; not checked in code.
- The hunt file behind the wide-binary orbit-shape row (W11).
- First-commit hashes for A1-A13, A15-A17, A20-A22 were taken from DR4MAP, not re-run here; gemini38, NLX1, L3K1 and the cubic-law paper were not checked.
- Whether DR4REC1 v1.1's archive repeats every v1.0 file (README line 672 says it adds the 11-24 decision; the v1.1 archive manifest was not opened).
- Which of two commits records the 12-02 decision: main has c7dbee4ca4; the 12-02b file cites 3acb8e590d, which exists in the object store but is on no branch.
- The 11-24 decision's own text says 'NOT committed' (freeze); git shows it committed as 824023a706 on 2026-11-24. Both readings listed, not resolved.

kappa = 1/2 FITTED; footings never pooled; not theory closed. Nothing here says the data favour the framework, and no DR4 number exists to say otherwise.
