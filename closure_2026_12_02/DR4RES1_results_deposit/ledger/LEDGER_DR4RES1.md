# DR4LED1 ledger: DR4RES1

- kappa = 1/2 FITTED; footings never pooled; a Newton-side result is "survives", never "confirmed"; nothing here says the data favour the framework. (closure_2026_12_02/DR4TL1_master_task_list/TASKS.md lines 7-8)
- DR3 numbers are code-path tests, never results (Amendment 7(e)). (dr4_push_2026_11_05/DP3_release_day/RELEASE_DAY_RUNBOOK_DR4.md section 4; dr4_release_day.sh line 306)

Mode: `dr4`; results folder: `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02` (read-only). The ledger relays: values and labels are copied from the files named; it computes no statistic and derives no label.
Each footing is on its own line; nothing is pooled. In the tables a `|` inside a value is written `\|` (markdown); LEDGER_DR4RES1.json holds every value exactly as the source gives it.

Row states: FILLED 30, WAITING 3, BY HAND 5, STATUS ONLY 37, PARSE FAILED 0, VOCAB FAIL 0

## 1. S1 (T1, wide binaries): FILLED
Status today: IN FORCE (headline for the adopted theory)

| footing | field | label/value | state | source |
|---|---|---|---|---|
| canonical | gamma-hat, sigma_fit, every sigma_sys (canonical) | `[canonical] gamma-hat 1.1375  sigma_fit 0.0475  sigma_sys (b) 0.04124999999999912  (a) 0.02  (e) 0.019237398472766138  (g2) 0.02216990983204  -> sigma_b 0.0629` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` |
| canonical | D2 rows: edges and distances (canonical) | `[canonical] D2 rows (Arm A anchor 1.1614): law-first excluded if gamma-hat <= 0.9727; screened excluded if >= 1.1887; sub-Newton if <= 0.8113; distances (g-1)/sigma +2.19, (anchor-g)/sigma +0.38; gate PASS` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` |
| canonical | gate word (canonical) | `PASS` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` |
| canonical | robustness (A3.2) (canonical) | `[canonical] robustness (A3.2): (a) UNDECIDED, (e) UNDECIDED, (g2) UNDECIDED` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` |
| canonical | LABEL (canonical) | `UNDECIDED` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` |
| canonical | label words (canonical) | `UNDECIDED: no verdict word; raw gamma-hat, every sigma and both distances reported` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` |
| alt | gamma-hat, sigma_fit, every sigma_sys (alt) | `[alt] gamma-hat 1.1575  sigma_fit 0.0487  sigma_sys (b) 0.02999999999999936  (a) 0.02  (e) 0.013817913720360397  (g2) 0.021937857868149686  -> sigma_b 0.0572` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` |
| alt | D2 rows: edges and distances (alt) | `[alt] D2 rows (Arm A anchor 1.1917): law-first excluded if gamma-hat <= 1.0201; screened excluded if >= 1.1716; sub-Newton if <= 0.8284; distances (g-1)/sigma +2.75, (anchor-g)/sigma +0.60; gate PASS` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` |
| alt | gate word (alt) | `PASS` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` |
| alt | robustness (A3.2) (alt) | `[alt] robustness (A3.2): (a) UNDECIDED, (e) SCREENED_EXCLUDED, (g2) UNDECIDED` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` |
| alt | LABEL (alt) | `UNDECIDED` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` |
| alt | label words (alt) | `UNDECIDED: no verdict word; raw gamma-hat, every sigma and both distances reported` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` |
| none | NSS-off rung status line (D7 N4) | `  NSS-off rung (D7 N4): IMPLEMENTED (catalogue given)` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` |
| none | splits, as printed | `  no split` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` |

Required beside it:
- Each footing has its own verdict line. A canonical / alt split is reported as a split, with no single headline. (dr4_push_2026_11_05/DP3_release_day/RELEASE_DAY_RUNBOOK_DR4.md lines 95-96 (Q4); condensed, read the cited lines)
- The word the D2 rows and the R rule give for v3s, on each footing, is the word for form B on wide binaries; a Newton-side reading is survival, never confirmation. (dr4_push_2026_11_05/DP3_release_day/RELEASE_DAY_RUNBOOK_DR4.md lines 100-101 (Form B, 11-15))
- A Newton-side reading is survival for v3s and for form B on this row, never confirmation. (prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-15_DR4_FORM_B_READING.md line 37 (CQ2 SEALED_PREDICTION.md lines 38-39: V3S vs Newton NOT SEPARABLE))
- No verdict word beyond the filed labels; "v3s survives", never "confirmed". (dr4_push_2026_11_05/DP3_release_day/RELEASE_DAY_RUNBOOK_DR4.md line 136)
- The §1.5 stability requirements are reported beside the verdict with no verdict weight; if they fail, that is said in the same sentence as the verdict. (dr4_push_2026_11_05/DP3_release_day/RELEASE_DAY_RUNBOOK_DR4.md lines 102-103)
- If the seed-mean entry or the NSS-off rung is not available, sigma_sys(b) is not computed with any substitute; the D2-row word for v3s and form B is UNDECIDED on each footing. (prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-24_DR4_SEED_MEAN_FALLBACK.md; prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-01_DR4_NSS_OFF_RUNG_NOT_BUILT.md; TASKS.md row W2; condensed, read the cited lines)
- On DR4, cut 7 (RUWE < 1.4 both) rejects every star whose consolidated astrometry did not come from AGIS, whatever its AGIS RUWE; the count of pairs lost to an empty RUWE is to be stated (owner decision 4 open). (closure_2026_12_02/DR4WBA_wide_binary_chain_audit/AUDIT.md lines 69-85 (R1); TASKS.md section 3 item 4; condensed, read the cited lines)
- "Optional tables not searched (Q10)" is true for cut 13's cones only; SEAPipe and crowded-field sources are inside the base extract and act elsewhere in the chain. (closure_2026_12_02/DR4WBA_wide_binary_chain_audit/AUDIT.md lines 101-109 (R3); condensed, read the cited lines)
- DR3 numbers are code-path tests, never results. (TASKS.md line 7; RELEASE_DAY_RUNBOOK_DR4.md section 4; condensed, read the cited lines)

By hand (no script produces these):
- the stability-requirement sentence beside the headline (section 1.5; no script prints it); needs: pipeline log, G10 ladder shifts, the NSS-off rung (dr4_push_2026_11_05/DP3_release_day/RELEASE_DAY_RUNBOOK_DR4.md lines 102-103; TASKS.md row P5)
- the R sentence beside the headline (see row P9); needs: row P9 (dr4_push_2026_11_05/DP3_release_day/RELEASE_DAY_RUNBOOK_DR4.md lines 129-130)

## 2. S2 (T1, wide binaries): FILLED
Status today: IN FORCE (headline for the adopted theory)

| footing | field | label/value | state | source |
|---|---|---|---|---|
| canonical | gamma-hat, sigma_fit, every sigma_sys (canonical) | `[canonical] gamma-hat 1.1375  sigma_fit 0.0475  sigma_sys (b) 0.04124999999999912  (a) 0.02  (e) 0.019237398472766138  (g2) 0.02216990983204  -> sigma_b 0.0629` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` |
| canonical | D2 rows: edges and distances (canonical) | `[canonical] D2 rows (Arm A anchor 1.1614): law-first excluded if gamma-hat <= 0.9727; screened excluded if >= 1.1887; sub-Newton if <= 0.8113; distances (g-1)/sigma +2.19, (anchor-g)/sigma +0.38; gate PASS` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` |
| canonical | gate word (canonical) | `PASS` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` |
| canonical | robustness (A3.2) (canonical) | `[canonical] robustness (A3.2): (a) UNDECIDED, (e) UNDECIDED, (g2) UNDECIDED` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` |
| canonical | LABEL (canonical) | `UNDECIDED` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` |
| canonical | label words (canonical) | `UNDECIDED: no verdict word; raw gamma-hat, every sigma and both distances reported` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` |
| alt | gamma-hat, sigma_fit, every sigma_sys (alt) | `[alt] gamma-hat 1.1575  sigma_fit 0.0487  sigma_sys (b) 0.02999999999999936  (a) 0.02  (e) 0.013817913720360397  (g2) 0.021937857868149686  -> sigma_b 0.0572` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` |
| alt | D2 rows: edges and distances (alt) | `[alt] D2 rows (Arm A anchor 1.1917): law-first excluded if gamma-hat <= 1.0201; screened excluded if >= 1.1716; sub-Newton if <= 0.8284; distances (g-1)/sigma +2.75, (anchor-g)/sigma +0.60; gate PASS` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` |
| alt | gate word (alt) | `PASS` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` |
| alt | robustness (A3.2) (alt) | `[alt] robustness (A3.2): (a) UNDECIDED, (e) SCREENED_EXCLUDED, (g2) UNDECIDED` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` |
| alt | LABEL (alt) | `UNDECIDED` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` |
| alt | label words (alt) | `UNDECIDED: no verdict word; raw gamma-hat, every sigma and both distances reported` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` |
| none | splits, as printed | `  no split` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` |

Required beside it:
- Each footing has its own verdict line. A canonical / alt split is reported as a split, with no single headline. (dr4_push_2026_11_05/DP3_release_day/RELEASE_DAY_RUNBOOK_DR4.md lines 95-96 (Q4); condensed, read the cited lines)
- A Newton-side reading is survival for v3s and for form B on this row, never confirmation. (prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-15_DR4_FORM_B_READING.md line 37 (CQ2 SEALED_PREDICTION.md lines 38-39: V3S vs Newton NOT SEPARABLE))
- No verdict word beyond the filed labels; "v3s survives", never "confirmed". (dr4_push_2026_11_05/DP3_release_day/RELEASE_DAY_RUNBOOK_DR4.md line 136)
- If the seed-mean entry or the NSS-off rung is not available, sigma_sys(b) is not computed with any substitute; the D2-row word for v3s and form B is UNDECIDED on each footing. (prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-24_DR4_SEED_MEAN_FALLBACK.md; prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-01_DR4_NSS_OFF_RUNG_NOT_BUILT.md; TASKS.md row W2; condensed, read the cited lines)

## 3. W1 (T1, wide binaries): FILLED
Status today: IN FORCE (headline for the adopted theory)

| footing | field | label/value | state | source |
|---|---|---|---|---|
| canonical | sigma_sys b (canonical) | `0.04124999999999912` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/sigma_sys_dr4.json` |
| canonical | sigma_sys a (canonical) | `0.02` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/sigma_sys_dr4.json` |
| canonical | sigma_sys e (canonical) | `0.019237398472766138` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/sigma_sys_dr4.json` |
| canonical | sigma_sys g2 (canonical) | `0.02216990983204` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/sigma_sys_dr4.json` |
| canonical | sigma_sys sigma_build (canonical) | `0.009565819461017647` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/sigma_sys_dr4.json` |
| canonical | sigma_sys seed_mean_entry (canonical) | `1.1417999999999948` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/sigma_sys_dr4.json` |
| canonical | sigma_sys delta_bar (canonical) | `0.001800000000000006` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/sigma_sys_dr4.json` |
| canonical | sigma_sys delta_bar_se (canonical) | `0.0022235290941773284` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/sigma_sys_dr4.json` |
| canonical | sigma_sys b_single_seed (canonical) | `0.057499999999998774` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/sigma_sys_dr4.json` |
| canonical | sigma_sys single_seed_nss_off_shift (canonical) | `-0.03249999999999931` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/sigma_sys_dr4.json` |
| canonical | printed shifts, spread and every sigma_sys (canonical) | `[canonical] shifts V1 ladder +0.0825, V2 ladder +0.0275, V3 NSS-off probe (s < 30 kAU) -0.0325; spread 0.1150; (b) 0.0575  (a) 0.0200  (e) 0.0244  (g2) 0.0222 [sigma_build 0.0096, seed-sweep manifest]` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/sigma_sys_dr4.out` |
| canonical | printed seed-mean entry line (canonical) | `[canonical] seed-mean NSS-off entry 1.1418 = base 1.1400 + Delta_bar +0.0018 (DP7 K 50, SE 0.0022); (b) single-seed 0.0575 vs seed-mean 0.0412; (e) single-seed 0.0244 vs seed-mean 0.0192; spread 0.1150 -> 0.0825; the seed-mean entry is the one in (b) and (e) (11-05c, filed 2026-11-08); single-seed values are information` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/sigma_sys_dr4.out` |
| canonical | RUWE < 1.2 information call (b) (canonical; O12r, no weight) | `0.05124999999999891` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/sigma_sys_dr4_ruwe_info.json` |
| alt | sigma_sys b (alt) | `0.02999999999999936` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/sigma_sys_dr4.json` |
| alt | sigma_sys a (alt) | `0.02` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/sigma_sys_dr4.json` |
| alt | sigma_sys e (alt) | `0.013817913720360397` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/sigma_sys_dr4.json` |
| alt | sigma_sys g2 (alt) | `0.021937857868149686` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/sigma_sys_dr4.json` |
| alt | sigma_sys sigma_build (alt) | `0.009014965770491705` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/sigma_sys_dr4.json` |
| alt | sigma_sys seed_mean_entry (alt) | `1.1578499999999945` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/sigma_sys_dr4.json` |
| alt | sigma_sys delta_bar (alt) | `0.005349999999999997` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/sigma_sys_dr4.json` |
| alt | sigma_sys delta_bar_se (alt) | `0.0020152606556483135` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/sigma_sys_dr4.json` |
| alt | sigma_sys b_single_seed (alt) | `0.04499999999999904` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/sigma_sys_dr4.json` |
| alt | sigma_sys single_seed_nss_off_shift (alt) | `-0.02999999999999936` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/sigma_sys_dr4.json` |
| alt | printed shifts, spread and every sigma_sys (alt) | `[alt] shifts V1 ladder +0.0600, V2 ladder +0.0325, V3 NSS-off probe (s < 30 kAU) -0.0300; spread 0.0900; (b) 0.0450  (a) 0.0200  (e) 0.0195  (g2) 0.0219 [sigma_build 0.0090, seed-sweep manifest]` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/sigma_sys_dr4.out` |
| alt | printed seed-mean entry line (alt) | `[alt] seed-mean NSS-off entry 1.1578 = base 1.1525 + Delta_bar +0.0053 (DP7 K 50, SE 0.0020); (b) single-seed 0.0450 vs seed-mean 0.0300; (e) single-seed 0.0195 vs seed-mean 0.0138; spread 0.0900 -> 0.0600; the seed-mean entry is the one in (b) and (e) (11-05c, filed 2026-11-08); single-seed values are information` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/sigma_sys_dr4.out` |
| alt | RUWE < 1.2 information call (b) (alt; O12r, no weight) | `0.03374999999999928` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/sigma_sys_dr4_ruwe_info.json` |
| none | seed-mean K (nss_off_seed_mean.K) | `50` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/sigma_sys_dr4.json` |
| none | seed-mean complete (nss_off_seed_mean.complete) | `true` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/sigma_sys_dr4.json` |
| none | nss_off_status in sigma_sys json | `IMPLEMENTED (catalogue given)` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/sigma_sys_dr4.json` |
| none | G11 rung fallback count line | `G11 rung: 570 of 9339 pairs reaching cut 13 had no cone; policy extract-fallback; the fallback flagged 0; the cones flagged 19 of 8769 covered` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/nss_off_fallback_counts.out` |
| none | seed-mean sweep fallback count line | `seed-mean sweep (k = 0 rung; the set is seed-independent): 570 pairs without a cone; policy extract-fallback; the fallback flagged 0; ~1.24 expected had cones existed` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/nss_off_fallback_counts.out` |
| none | fallback policy line | `fallback policy as decided (2026-11-15b Q2): yes` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/nss_off_fallback_counts.out` |

Required beside it:
- (b)'s three entries (R_chance < 0.001, 3-20 kAU, the NSS-off seed-mean entry γ̂_0 + Δ̄ with Δ̄, its SE and K); beside it, information: the single-seed NSS-off shift and the (b) it would give, and the RUWE < 1.2 call's (b) from sigma_sys_dr4_ruwe_info.json (O12r, no weight). (dr4_push_2026_11_05/DP3_release_day/RELEASE_DAY_RUNBOOK_DR4.md lines 122-125 (template); condensed, read the cited lines)
- "<n> rung pairs reached cut 13 with no cone and took the extract fallback; it flagged <f>" for G11 and for the sweep's k = 0 rung (dr4_push_2026_11_05/DP3_release_day/RELEASE_DAY_RUNBOOK_DR4.md lines 126-127 (template, Q2))
- The NSS-off rung can contain no star with NSS-origin astrometry (its RUWE is NULL on DR4); on DR3 too the rung held no astrometric binary. The rung's off/on shift has therefore never measured astrometric-binary contamination. Direction of either DR4-only difference on sigma_sys(b): not known. (closure_2026_12_02/DR4WBA_wide_binary_chain_audit/AUDIT.md lines 87-99 (R2); TASKS.md section 2a step G11; condensed, read the cited lines)
- D7 N4.3: the 3-20 kAU ladder rung fails the 1-sigma_fit rule in ~40 % of MOCK repeats under a correct model (CFG943); stated beside any systematic-limited reading (dr4_push_2026_11_05/DP3_release_day/dr4_outcome_map.py (printed fixed line); dr4_push_2026_11_05/DP3_release_day/RELEASE_DAY_RUNBOOK_DR4.md lines 90-92)
- If the seed-mean entry or the NSS-off rung is not available, sigma_sys(b) is not computed with any substitute; the D2-row word for v3s and form B is UNDECIDED on each footing. (prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-24_DR4_SEED_MEAN_FALLBACK.md; prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-01_DR4_NSS_OFF_RUNG_NOT_BUILT.md; TASKS.md row W2; condensed, read the cited lines)

## 4. W2 (T1, wide binaries): FILLED
Status today: IN FORCE (headline for the adopted theory)

| footing | field | label/value | state | source |
|---|---|---|---|---|
| none | NSS-off rung status line (D7 N4) | `  NSS-off rung (D7 N4): IMPLEMENTED (catalogue given)` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` |
| none | nss_off_status.txt | `IMPLEMENTED (DP1 REPRODUCED)` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/nss_off_status.txt` |
| none | NEEDS OWNER lines of the release log | *NO MATCH (allowed)* | NO MATCH (allowed) | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/release_day.log` |

Required beside it:
- If the seed-mean entry or the NSS-off rung is not available, sigma_sys(b) is not computed with any substitute; the D2-row word for v3s and form B is UNDECIDED on each footing. (prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-24_DR4_SEED_MEAN_FALLBACK.md; prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-01_DR4_NSS_OFF_RUNG_NOT_BUILT.md; TASKS.md row W2; condensed, read the cited lines)
- If the sweep finishes later, resume with the same settings and let the label follow the frozen rows. (TASKS.md row W2 task; condensed, read the cited lines)

## 5. MW15 (T1, Milky Way): FILLED
Status today: IN FORCE (scored)

| footing | field | label/value | state | source |
|---|---|---|---|---|
| none | n_disc | `33741` | FILLED | `closure_2026_11_25/SB1_self_built_dr4_curve/sb1_dr4.json` |
| none | slope_15_27p5 | `-0.33857030660009885` | FILLED | `closure_2026_11_25/SB1_self_built_dr4_curve/sb1_dr4.json` |
| none | slope_err | `0.16952084344664367` | FILLED | `closure_2026_11_25/SB1_self_built_dr4_curve/sb1_dr4.json` |
| none | slope_15_22 | `-0.3110749286144929` | FILLED | `closure_2026_11_25/SB1_self_built_dr4_curve/sb1_dr4.json` |
| none | h_vR2 | `Infinity` | FILLED | `closure_2026_11_25/SB1_self_built_dr4_curve/sb1_dr4.json` |
| none | disc sample line | `disc sample: 33741 (Ou+24: 33,335)` | FILLED | `closure_2026_11_25/SB1_self_built_dr4_curve/sb1_dr4.out` |
| none | bins line | `bins 41; <v_R^2> scale length inf kpc (Ou+24 ~25)` | FILLED | `closure_2026_11_25/SB1_self_built_dr4_curve/sb1_dr4.out` |
| none | A2.6 counts line (SPM1 report) | `A2.6 counts: {"stars": 120309, "written": 120293, "no_counterpart": 12, "one": 106161, "several": 14136, "dr4_id_differs": 1947, "from_gaia_source": 119493, "from_all_source": 800, "dropped": {"no_counterpart": 12, "pm_null": 4}}` | FILLED | `closure_2026_12_02/DR4BLK1_bulk_transport/spm1_dr4_report.out` |
| none | K4 line of the SPM1 report (A2.5: beside every SB1 output; DR4MWA R7) | `K4 median \|DR4 - DR3\| pmra 0.03354, pmdec 0.03513 mas/yr (< 0.1 each) -> PASS` | FILLED | `closure_2026_12_02/DR4BLK1_bulk_transport/spm1_dr4_report.out` |
| none | K4 word | `PASS` | FILLED | `closure_2026_12_02/DR4BLK1_bulk_transport/spm1_dr4_report.out` |

Required beside it:
- If no error is found, the run goes ahead and K4's two values are printed beside every SB1 output. (closure_2026_11_25/SB1_self_built_dr4_curve/AMENDMENT_A2.md lines 76-77 (A2.5); closure_2026_12_02/DR4MWA_milky_way_path_audit/AUDIT.md lines 116-121 (R7: no script carries them; by hand))
- One NaN sigma_stat turns every P2 row into NOT DIAGNOSTIC with no warning; check that every sigma in sb1_dr4_mwb1.json is finite before scoring. (closure_2026_12_02/DR4MWA_milky_way_path_audit/AUDIT.md lines 135-141 (I1); condensed, read the cited lines)
- DR3 numbers are code-path tests, never results. (TASKS.md line 7; RELEASE_DAY_RUNBOOK_DR4.md section 4; condensed, read the cited lines)

By hand (no script produces these):
- A2.6 counts in each of SB1's DR4 bins (the fetch reports them in the DR3 gate's bins over all 120,309 stars); needs: sb1_pm_dr4.csv against sb1_dr4.json edges (closure_2026_12_02/DR4MWA_milky_way_path_audit/AUDIT.md lines 123-131 (R8))
- check sb1_dr4.json is finite before scoring; needs: sb1_dr4.json (TASKS.md section 2b; closure_2026_12_02/DR4MWA_milky_way_path_audit/AUDIT.md I1)
- information lines: counterparts beyond 60 mas or outside ESA's magnitude window; rows with a proper motion of exactly 0; the no-counterpart rate; needs: SPM1 output files (TASKS.md section 2b; closure_2026_12_02/DR4MWA_milky_way_path_audit/AUDIT.md R1, R4)

## 6. MW19 (T1, Milky Way): FILLED
Status today: word as frozen: SPM1 NOT READY: T2 (RESULT.md, d27fbf156b 2026-12-01 10:16 EST). T1 16/16 PASS, twins bite; T…

| footing | field | label/value | state | source |
|---|---|---|---|---|
| none | proper motions line | `proper motions: curated 120297 of 120297 (241 queries); all-source asked 804, got 804 (2 queries)` | FILLED | `closure_2026_12_02/DR4BLK1_bulk_transport/spm1_dr4_report.out` |
| none | A2.6 counts line | `A2.6 counts: {"stars": 120309, "written": 120293, "no_counterpart": 12, "one": 106161, "several": 14136, "dr4_id_differs": 1947, "from_gaia_source": 119493, "from_all_source": 800, "dropped": {"no_counterpart": 12, "pm_null": 4}}` | FILLED | `closure_2026_12_02/DR4BLK1_bulk_transport/spm1_dr4_report.out` |
| none | K4 line of the SPM1 report (A2.5: beside every SB1 output; DR4MWA R7) | `K4 median \|DR4 - DR3\| pmra 0.03354, pmdec 0.03513 mas/yr (< 0.1 each) -> PASS` | FILLED | `closure_2026_12_02/DR4BLK1_bulk_transport/spm1_dr4_report.out` |
| none | K4 word | `PASS` | FILLED | `closure_2026_12_02/DR4BLK1_bulk_transport/spm1_dr4_report.out` |
| none | files line | `files: sb1_pm_dr4.csv sha256 171a0fca8a5b30cd3361d71af7a842eef3d127cc2bbacadf8d2fe5db9b169935 (120293 rows); sb1_pm_dr4_single.csv sha256 49bb0fcf21627bba90b11b2b933086b8ee098b822473364fbeb2de8007aa9d99` | FILLED | `closure_2026_12_02/DR4BLK1_bulk_transport/spm1_dr4_report.out` |

Required beside it:
- Word, as frozen: SPM1 NOT READY: T2 (closure_2026_12_01/SPM1_sb1_dr4_pm_fetch/RESULT.md line 7)
- The words do not block the script mechanically: only the missing GO line does (exit 10). (inventory_milky_way.json MW19 what_each_outcome_would_be_called; condensed, read the cited lines)

By hand (no script produces these):
- record the archive retries as transport; needs: fetch log (TASKS.md row MW19 task)

## 7. MW20 (T1, Milky Way): FILLED
Status today: word as frozen: SMF1 NOT READY: twin 1 does not bite (RESULT.md, ce34b57f4f 2026-12-01). K1-K5 9/9 pass; twin…

| footing | field | label/value | state | source |
|---|---|---|---|---|
| none | gaia_release of the built file | `DR4` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/sb1_dr4_mwb1.json` |
| none | sb1_info.input_sha256 | `0233ce0e71bd920fd2215bc9d59fc1a02a7b6895895ea67fdc192094ef33c978` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/sb1_dr4_mwb1.json` |
| none | sb1_info.bins_dropped_R | `30.86178970678161`<br>`61.97555541741785` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/sb1_dr4_mwb1.json` |
| none | K4 line of the SPM1 report, beside (A2.5; DR4MWA R7; absent for a published analysis) | `K4 median \|DR4 - DR3\| pmra 0.03354, pmdec 0.03513 mas/yr (< 0.1 each) -> PASS` | FILLED | `closure_2026_12_02/DR4BLK1_bulk_transport/spm1_dr4_report.out` |

Required beside it:
- Word, as frozen: SMF1 NOT READY: twin 1 does not bite (closure_2026_12_01/SMF1_sb1_mwb1_measurement_file/RESULT.md line 6)
- If no error is found, the run goes ahead and K4's two values are printed beside every SB1 output. (closure_2026_11_25/SB1_self_built_dr4_curve/AMENDMENT_A2.md lines 76-77 (A2.5); closure_2026_12_02/DR4MWA_milky_way_path_audit/AUDIT.md lines 116-121 (R7: no script carries them; by hand))
- One NaN sigma_stat turns every P2 row into NOT DIAGNOSTIC with no warning; check that every sigma in sb1_dr4_mwb1.json is finite before scoring. (closure_2026_12_02/DR4MWA_milky_way_path_audit/AUDIT.md lines 135-141 (I1); condensed, read the cited lines)

## 8. MW1 (T1, Milky Way): FILLED
Status today: IN FORCE (scored)

| footing | field | label/value | state | source |
|---|---|---|---|---|
| canonical | per-analysis label P2_vector (canonical) | `{"analysis": "SB1 self-built (Gaia DR4)", "value": "NOT DIAGNOSTIC"}` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/mwb1_score.out` |
| canonical | COMMON label P2_vector (canonical) | `NOT DIAGNOSTIC` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/mwb1_score.out` |
| canonical | data line P2_vector (canonical; printed by --dr3-rehearsal only) | *NOT IN THIS MODE* mwb1_score.py --score prints labels only (closure_2026_11_24/MWB1_milky_way_dr4_scorer/mwb1_score.py lines 363-371): on DR4 the numbers are not in stdout | NOT IN THIS MODE | `-` |
| alt | per-analysis label P2_vector (alt) | `{"analysis": "SB1 self-built (Gaia DR4)", "value": "NOT DIAGNOSTIC"}` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/mwb1_score.out` |
| alt | COMMON label P2_vector (alt) | `NOT DIAGNOSTIC` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/mwb1_score.out` |
| alt | data line P2_vector (alt; printed by --dr3-rehearsal only) | *NOT IN THIS MODE* mwb1_score.py --score prints labels only (closure_2026_11_24/MWB1_milky_way_dr4_scorer/mwb1_score.py lines 363-371): on DR4 the numbers are not in stdout | NOT IN THIS MODE | `-` |
| none | K4 line of the SPM1 report, beside (A2.5; DR4MWA R7; absent for a published analysis) | `K4 median \|DR4 - DR3\| pmra 0.03354, pmdec 0.03513 mas/yr (< 0.1 each) -> PASS` | FILLED | `closure_2026_12_02/DR4BLK1_bulk_transport/spm1_dr4_report.out` |

Required beside it:
- FRAMEWORK-SUPPORTED is vs the NFW fitted to DR3, never 'confirmed', never 'LambdaCDM excluded'; BOTH EXCLUDED counts as a framework fail. (campaign_fresh_gravity/CFG553_sealed_gaia_dr4_predictions/FROZEN_CRITERIA.md lines 85-88; inventory_milky_way.json MW1 what_each_outcome_would_be_called; condensed, read the cited lines)
- A tie (LEVEL / NOT DIAGNOSTIC / NO VERDICT) is a win for neither side. (inventory_milky_way.json standing_words; condensed, read the cited lines)
- If no error is found, the run goes ahead and K4's two values are printed beside every SB1 output. (closure_2026_11_25/SB1_self_built_dr4_curve/AMENDMENT_A2.md lines 76-77 (A2.5); closure_2026_12_02/DR4MWA_milky_way_path_audit/AUDIT.md lines 116-121 (R7: no script carries them; by hand))
- DR3 numbers are code-path tests, never results. (TASKS.md line 7; RELEASE_DAY_RUNBOOK_DR4.md section 4; condensed, read the cited lines)

By hand (no script produces these):
- the data values of this row on DR4 (mwb1_score.py --score prints labels only); needs: the measurement file sb1_dr4_mwb1.json, or a by-hand read (closure_2026_11_24/MWB1_milky_way_dr4_scorer/mwb1_score.py lines 363-371)
- LFL1's label of the same row printed beside this one; needs: rows MW21 / MW22 (inventory_milky_way.json MW1 task)

**NEEDS LEAD:** Which qualifier a P2 label carries while the publication window is open is not settled (owner decision 7 open); two files use different words for SB1-only labels; and the runbook's result template still says no Milky Way row is scored for the adopted theory, which decision 11-24b reverses for these rows. For MW1 also: the P2 vector's radial range has two readings.
- reading: If SB1 is the only qualifying analysis for P2 when the window closes, the row's label is SB1's, printed with the words "self-built only; not independent of the theory's author". (prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-25_DR4_SELF_BUILT_CURVE.md lines 24-26)
- reading: If SB1 is the only analysis, the label carries "self-built only" (LFL1's own label). (closure_2026_11_28/LFL1_like_for_like_milky_way/FROZEN_CRITERIA.md line 67)
- reading: MWB1 prints the sealed labels and a COMMON line with no qualifier; no frozen word covers SB1's label while the window is open (question for the owner). (closure_2026_12_02/DR4MWA_milky_way_path_audit/AUDIT.md lines 104-114 (R6); TASKS.md section 3 item 7)
- reading: "No Milky Way row is scored for the adopted theory (Q9)" (result template). (dr4_push_2026_11_05/DP3_release_day/RELEASE_DAY_RUNBOOK_DR4.md lines 108-109 and 131-132)
- reading: This file reverses Q9 (a) for the rows below and nothing else. (prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-24b_DR4_MILKY_WAY_SEAL.md line 7)
- reading: Decision 11-24b section 2: R = 5 to 27 kpc. (prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-24b_DR4_MILKY_WAY_SEAL.md section 2)
- reading: mwb1_score.py interpolates on the combined P2 + P5 grid and keeps every measured point inside 5-60 kpc; the two agree for the self-built curve and differ for a published curve that reaches past 30 kpc. (closure_2026_11_24/MWB1_milky_way_dr4_scorer/mwb1_score.py lines 80-90, 143-149; TASKS.md section 7)

## 9. MW2 (T1, Milky Way): FILLED
Status today: IN FORCE (scored)

| footing | field | label/value | state | source |
|---|---|---|---|---|
| canonical | per-analysis label P2_Vc_R0 (canonical) | `{"analysis": "SB1 self-built (Gaia DR4)", "value": "NOT DIAGNOSTIC"}` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/mwb1_score.out` |
| canonical | COMMON label P2_Vc_R0 (canonical) | `NOT DIAGNOSTIC` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/mwb1_score.out` |
| canonical | data line P2_Vc_R0 (canonical; printed by --dr3-rehearsal only) | *NOT IN THIS MODE* mwb1_score.py --score prints labels only (closure_2026_11_24/MWB1_milky_way_dr4_scorer/mwb1_score.py lines 363-371): on DR4 the numbers are not in stdout | NOT IN THIS MODE | `-` |
| alt | per-analysis label P2_Vc_R0 (alt) | `{"analysis": "SB1 self-built (Gaia DR4)", "value": "NOT DIAGNOSTIC"}` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/mwb1_score.out` |
| alt | COMMON label P2_Vc_R0 (alt) | `NOT DIAGNOSTIC` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/mwb1_score.out` |
| alt | data line P2_Vc_R0 (alt; printed by --dr3-rehearsal only) | *NOT IN THIS MODE* mwb1_score.py --score prints labels only (closure_2026_11_24/MWB1_milky_way_dr4_scorer/mwb1_score.py lines 363-371): on DR4 the numbers are not in stdout | NOT IN THIS MODE | `-` |
| none | K4 line of the SPM1 report, beside (A2.5; DR4MWA R7; absent for a published analysis) | `K4 median \|DR4 - DR3\| pmra 0.03354, pmdec 0.03513 mas/yr (< 0.1 each) -> PASS` | FILLED | `closure_2026_12_02/DR4BLK1_bulk_transport/spm1_dr4_report.out` |

Required beside it:
- FRAMEWORK-SUPPORTED is vs the NFW fitted to DR3, never 'confirmed', never 'LambdaCDM excluded'; BOTH EXCLUDED counts as a framework fail. (campaign_fresh_gravity/CFG553_sealed_gaia_dr4_predictions/FROZEN_CRITERIA.md lines 85-88; inventory_milky_way.json MW1 what_each_outcome_would_be_called; condensed, read the cited lines)
- A tie (LEVEL / NOT DIAGNOSTIC / NO VERDICT) is a win for neither side. (inventory_milky_way.json standing_words; condensed, read the cited lines)
- If no error is found, the run goes ahead and K4's two values are printed beside every SB1 output. (closure_2026_11_25/SB1_self_built_dr4_curve/AMENDMENT_A2.md lines 76-77 (A2.5); closure_2026_12_02/DR4MWA_milky_way_path_audit/AUDIT.md lines 116-121 (R7: no script carries them; by hand))
- DR3 numbers are code-path tests, never results. (TASKS.md line 7; RELEASE_DAY_RUNBOOK_DR4.md section 4; condensed, read the cited lines)

By hand (no script produces these):
- the data values of this row on DR4 (mwb1_score.py --score prints labels only); needs: the measurement file sb1_dr4_mwb1.json, or a by-hand read (closure_2026_11_24/MWB1_milky_way_dr4_scorer/mwb1_score.py lines 363-371)
- LFL1's label of the same row printed beside this one; needs: rows MW21 / MW22 (inventory_milky_way.json MW1 task)

**NEEDS LEAD:** Which qualifier a P2 label carries while the publication window is open is not settled (owner decision 7 open); two files use different words for SB1-only labels; and the runbook's result template still says no Milky Way row is scored for the adopted theory, which decision 11-24b reverses for these rows.
- reading: If SB1 is the only qualifying analysis for P2 when the window closes, the row's label is SB1's, printed with the words "self-built only; not independent of the theory's author". (prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-25_DR4_SELF_BUILT_CURVE.md lines 24-26)
- reading: If SB1 is the only analysis, the label carries "self-built only" (LFL1's own label). (closure_2026_11_28/LFL1_like_for_like_milky_way/FROZEN_CRITERIA.md line 67)
- reading: MWB1 prints the sealed labels and a COMMON line with no qualifier; no frozen word covers SB1's label while the window is open (question for the owner). (closure_2026_12_02/DR4MWA_milky_way_path_audit/AUDIT.md lines 104-114 (R6); TASKS.md section 3 item 7)
- reading: "No Milky Way row is scored for the adopted theory (Q9)" (result template). (dr4_push_2026_11_05/DP3_release_day/RELEASE_DAY_RUNBOOK_DR4.md lines 108-109 and 131-132)
- reading: This file reverses Q9 (a) for the rows below and nothing else. (prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-24b_DR4_MILKY_WAY_SEAL.md line 7)

## 10. MW3 (T1, Milky Way): FILLED
Status today: IN FORCE (scored)

| footing | field | label/value | state | source |
|---|---|---|---|---|
| canonical | per-analysis label P2_V20 (canonical) | `{"analysis": "SB1 self-built (Gaia DR4)", "value": "NOT DIAGNOSTIC"}` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/mwb1_score.out` |
| canonical | COMMON label P2_V20 (canonical) | `NOT DIAGNOSTIC` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/mwb1_score.out` |
| canonical | data line P2_V20 (canonical; printed by --dr3-rehearsal only) | *NOT IN THIS MODE* mwb1_score.py --score prints labels only (closure_2026_11_24/MWB1_milky_way_dr4_scorer/mwb1_score.py lines 363-371): on DR4 the numbers are not in stdout | NOT IN THIS MODE | `-` |
| alt | per-analysis label P2_V20 (alt) | `{"analysis": "SB1 self-built (Gaia DR4)", "value": "NOT DIAGNOSTIC"}` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/mwb1_score.out` |
| alt | COMMON label P2_V20 (alt) | `NOT DIAGNOSTIC` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/mwb1_score.out` |
| alt | data line P2_V20 (alt; printed by --dr3-rehearsal only) | *NOT IN THIS MODE* mwb1_score.py --score prints labels only (closure_2026_11_24/MWB1_milky_way_dr4_scorer/mwb1_score.py lines 363-371): on DR4 the numbers are not in stdout | NOT IN THIS MODE | `-` |
| none | K4 line of the SPM1 report, beside (A2.5; DR4MWA R7; absent for a published analysis) | `K4 median \|DR4 - DR3\| pmra 0.03354, pmdec 0.03513 mas/yr (< 0.1 each) -> PASS` | FILLED | `closure_2026_12_02/DR4BLK1_bulk_transport/spm1_dr4_report.out` |

Required beside it:
- FRAMEWORK-SUPPORTED is vs the NFW fitted to DR3, never 'confirmed', never 'LambdaCDM excluded'; BOTH EXCLUDED counts as a framework fail. (campaign_fresh_gravity/CFG553_sealed_gaia_dr4_predictions/FROZEN_CRITERIA.md lines 85-88; inventory_milky_way.json MW1 what_each_outcome_would_be_called; condensed, read the cited lines)
- A tie (LEVEL / NOT DIAGNOSTIC / NO VERDICT) is a win for neither side. (inventory_milky_way.json standing_words; condensed, read the cited lines)
- If no error is found, the run goes ahead and K4's two values are printed beside every SB1 output. (closure_2026_11_25/SB1_self_built_dr4_curve/AMENDMENT_A2.md lines 76-77 (A2.5); closure_2026_12_02/DR4MWA_milky_way_path_audit/AUDIT.md lines 116-121 (R7: no script carries them; by hand))
- DR3 numbers are code-path tests, never results. (TASKS.md line 7; RELEASE_DAY_RUNBOOK_DR4.md section 4; condensed, read the cited lines)

By hand (no script produces these):
- the data values of this row on DR4 (mwb1_score.py --score prints labels only); needs: the measurement file sb1_dr4_mwb1.json, or a by-hand read (closure_2026_11_24/MWB1_milky_way_dr4_scorer/mwb1_score.py lines 363-371)
- LFL1's label of the same row printed beside this one; needs: rows MW21 / MW22 (inventory_milky_way.json MW1 task)

**NEEDS LEAD:** Which qualifier a P2 label carries while the publication window is open is not settled (owner decision 7 open); two files use different words for SB1-only labels; and the runbook's result template still says no Milky Way row is scored for the adopted theory, which decision 11-24b reverses for these rows.
- reading: If SB1 is the only qualifying analysis for P2 when the window closes, the row's label is SB1's, printed with the words "self-built only; not independent of the theory's author". (prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-25_DR4_SELF_BUILT_CURVE.md lines 24-26)
- reading: If SB1 is the only analysis, the label carries "self-built only" (LFL1's own label). (closure_2026_11_28/LFL1_like_for_like_milky_way/FROZEN_CRITERIA.md line 67)
- reading: MWB1 prints the sealed labels and a COMMON line with no qualifier; no frozen word covers SB1's label while the window is open (question for the owner). (closure_2026_12_02/DR4MWA_milky_way_path_audit/AUDIT.md lines 104-114 (R6); TASKS.md section 3 item 7)
- reading: "No Milky Way row is scored for the adopted theory (Q9)" (result template). (dr4_push_2026_11_05/DP3_release_day/RELEASE_DAY_RUNBOOK_DR4.md lines 108-109 and 131-132)
- reading: This file reverses Q9 (a) for the rows below and nothing else. (prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-24b_DR4_MILKY_WAY_SEAL.md line 7)

## 11. MW4 (T1, Milky Way): FILLED
Status today: IN FORCE (scored)

| footing | field | label/value | state | source |
|---|---|---|---|---|
| canonical | per-analysis label P2_slope_15_22 (canonical) | `{"analysis": "SB1 self-built (Gaia DR4)", "value": "NOT DIAGNOSTIC"}` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/mwb1_score.out` |
| canonical | COMMON label P2_slope_15_22 (canonical) | `NOT DIAGNOSTIC` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/mwb1_score.out` |
| canonical | data line P2_slope_15_22 (canonical; printed by --dr3-rehearsal only) | *NOT IN THIS MODE* mwb1_score.py --score prints labels only (closure_2026_11_24/MWB1_milky_way_dr4_scorer/mwb1_score.py lines 363-371): on DR4 the numbers are not in stdout | NOT IN THIS MODE | `-` |
| alt | per-analysis label P2_slope_15_22 (alt) | `{"analysis": "SB1 self-built (Gaia DR4)", "value": "NOT DIAGNOSTIC"}` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/mwb1_score.out` |
| alt | COMMON label P2_slope_15_22 (alt) | `NOT DIAGNOSTIC` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/mwb1_score.out` |
| alt | data line P2_slope_15_22 (alt; printed by --dr3-rehearsal only) | *NOT IN THIS MODE* mwb1_score.py --score prints labels only (closure_2026_11_24/MWB1_milky_way_dr4_scorer/mwb1_score.py lines 363-371): on DR4 the numbers are not in stdout | NOT IN THIS MODE | `-` |
| none | K4 line of the SPM1 report, beside (A2.5; DR4MWA R7; absent for a published analysis) | `K4 median \|DR4 - DR3\| pmra 0.03354, pmdec 0.03513 mas/yr (< 0.1 each) -> PASS` | FILLED | `closure_2026_12_02/DR4BLK1_bulk_transport/spm1_dr4_report.out` |

Required beside it:
- FRAMEWORK-SUPPORTED is vs the NFW fitted to DR3, never 'confirmed', never 'LambdaCDM excluded'; BOTH EXCLUDED counts as a framework fail. (campaign_fresh_gravity/CFG553_sealed_gaia_dr4_predictions/FROZEN_CRITERIA.md lines 85-88; inventory_milky_way.json MW1 what_each_outcome_would_be_called; condensed, read the cited lines)
- A tie (LEVEL / NOT DIAGNOSTIC / NO VERDICT) is a win for neither side. (inventory_milky_way.json standing_words; condensed, read the cited lines)
- If no error is found, the run goes ahead and K4's two values are printed beside every SB1 output. (closure_2026_11_25/SB1_self_built_dr4_curve/AMENDMENT_A2.md lines 76-77 (A2.5); closure_2026_12_02/DR4MWA_milky_way_path_audit/AUDIT.md lines 116-121 (R7: no script carries them; by hand))
- DR3 numbers are code-path tests, never results. (TASKS.md line 7; RELEASE_DAY_RUNBOOK_DR4.md section 4; condensed, read the cited lines)

By hand (no script produces these):
- the data values of this row on DR4 (mwb1_score.py --score prints labels only); needs: the measurement file sb1_dr4_mwb1.json, or a by-hand read (closure_2026_11_24/MWB1_milky_way_dr4_scorer/mwb1_score.py lines 363-371)
- LFL1's label of the same row printed beside this one; needs: rows MW21 / MW22 (inventory_milky_way.json MW1 task)

**NEEDS LEAD:** Which qualifier a P2 label carries while the publication window is open is not settled (owner decision 7 open); two files use different words for SB1-only labels; and the runbook's result template still says no Milky Way row is scored for the adopted theory, which decision 11-24b reverses for these rows.
- reading: If SB1 is the only qualifying analysis for P2 when the window closes, the row's label is SB1's, printed with the words "self-built only; not independent of the theory's author". (prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-25_DR4_SELF_BUILT_CURVE.md lines 24-26)
- reading: If SB1 is the only analysis, the label carries "self-built only" (LFL1's own label). (closure_2026_11_28/LFL1_like_for_like_milky_way/FROZEN_CRITERIA.md line 67)
- reading: MWB1 prints the sealed labels and a COMMON line with no qualifier; no frozen word covers SB1's label while the window is open (question for the owner). (closure_2026_12_02/DR4MWA_milky_way_path_audit/AUDIT.md lines 104-114 (R6); TASKS.md section 3 item 7)
- reading: "No Milky Way row is scored for the adopted theory (Q9)" (result template). (dr4_push_2026_11_05/DP3_release_day/RELEASE_DAY_RUNBOOK_DR4.md lines 108-109 and 131-132)
- reading: This file reverses Q9 (a) for the rows below and nothing else. (prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-24b_DR4_MILKY_WAY_SEAL.md line 7)

## 12. MW5 (T1, Milky Way): FILLED
Status today: IN FORCE (scored)

| footing | field | label/value | state | source |
|---|---|---|---|---|
| canonical | per-analysis label P2_slope_15_27.5 (canonical) | `{"analysis": "SB1 self-built (Gaia DR4)", "value": "NOT DIAGNOSTIC"}` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/mwb1_score.out` |
| canonical | COMMON label P2_slope_15_27.5 (canonical) | `NOT DIAGNOSTIC` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/mwb1_score.out` |
| canonical | data line P2_slope_15_27.5 (canonical; printed by --dr3-rehearsal only) | *NOT IN THIS MODE* mwb1_score.py --score prints labels only (closure_2026_11_24/MWB1_milky_way_dr4_scorer/mwb1_score.py lines 363-371): on DR4 the numbers are not in stdout | NOT IN THIS MODE | `-` |
| alt | per-analysis label P2_slope_15_27.5 (alt) | `{"analysis": "SB1 self-built (Gaia DR4)", "value": "NOT DIAGNOSTIC"}` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/mwb1_score.out` |
| alt | COMMON label P2_slope_15_27.5 (alt) | `NOT DIAGNOSTIC` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/mwb1_score.out` |
| alt | data line P2_slope_15_27.5 (alt; printed by --dr3-rehearsal only) | *NOT IN THIS MODE* mwb1_score.py --score prints labels only (closure_2026_11_24/MWB1_milky_way_dr4_scorer/mwb1_score.py lines 363-371): on DR4 the numbers are not in stdout | NOT IN THIS MODE | `-` |
| none | K4 line of the SPM1 report, beside (A2.5; DR4MWA R7; absent for a published analysis) | `K4 median \|DR4 - DR3\| pmra 0.03354, pmdec 0.03513 mas/yr (< 0.1 each) -> PASS` | FILLED | `closure_2026_12_02/DR4BLK1_bulk_transport/spm1_dr4_report.out` |

Required beside it:
- FRAMEWORK-SUPPORTED is vs the NFW fitted to DR3, never 'confirmed', never 'LambdaCDM excluded'; BOTH EXCLUDED counts as a framework fail. (campaign_fresh_gravity/CFG553_sealed_gaia_dr4_predictions/FROZEN_CRITERIA.md lines 85-88; inventory_milky_way.json MW1 what_each_outcome_would_be_called; condensed, read the cited lines)
- A tie (LEVEL / NOT DIAGNOSTIC / NO VERDICT) is a win for neither side. (inventory_milky_way.json standing_words; condensed, read the cited lines)
- If no error is found, the run goes ahead and K4's two values are printed beside every SB1 output. (closure_2026_11_25/SB1_self_built_dr4_curve/AMENDMENT_A2.md lines 76-77 (A2.5); closure_2026_12_02/DR4MWA_milky_way_path_audit/AUDIT.md lines 116-121 (R7: no script carries them; by hand))
- DR3 numbers are code-path tests, never results. (TASKS.md line 7; RELEASE_DAY_RUNBOOK_DR4.md section 4; condensed, read the cited lines)
- State CFG532's convention number and MWB1's number separately (A2.8 says they differ). (TASKS.md row MW5 task; SB1 AMENDMENT_A2.md A2.8; condensed, read the cited lines)

By hand (no script produces these):
- the data values of this row on DR4 (mwb1_score.py --score prints labels only); needs: the measurement file sb1_dr4_mwb1.json, or a by-hand read (closure_2026_11_24/MWB1_milky_way_dr4_scorer/mwb1_score.py lines 363-371)
- LFL1's label of the same row printed beside this one; needs: rows MW21 / MW22 (inventory_milky_way.json MW1 task)

**NEEDS LEAD:** Which qualifier a P2 label carries while the publication window is open is not settled (owner decision 7 open); two files use different words for SB1-only labels; and the runbook's result template still says no Milky Way row is scored for the adopted theory, which decision 11-24b reverses for these rows.
- reading: If SB1 is the only qualifying analysis for P2 when the window closes, the row's label is SB1's, printed with the words "self-built only; not independent of the theory's author". (prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-25_DR4_SELF_BUILT_CURVE.md lines 24-26)
- reading: If SB1 is the only analysis, the label carries "self-built only" (LFL1's own label). (closure_2026_11_28/LFL1_like_for_like_milky_way/FROZEN_CRITERIA.md line 67)
- reading: MWB1 prints the sealed labels and a COMMON line with no qualifier; no frozen word covers SB1's label while the window is open (question for the owner). (closure_2026_12_02/DR4MWA_milky_way_path_audit/AUDIT.md lines 104-114 (R6); TASKS.md section 3 item 7)
- reading: "No Milky Way row is scored for the adopted theory (Q9)" (result template). (dr4_push_2026_11_05/DP3_release_day/RELEASE_DAY_RUNBOOK_DR4.md lines 108-109 and 131-132)
- reading: This file reverses Q9 (a) for the rows below and nothing else. (prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-24b_DR4_MILKY_WAY_SEAL.md line 7)

## 13. MW21 (T1, Milky Way): FILLED
Status today: IN FORCE (scored; its own label, beside the sealed one)

| footing | field | label/value | state | source |
|---|---|---|---|---|
| canonical | vector lines (canonical) | `{"analysis": "SB1 self-built (Gaia DR4)", "value": "  [canonical] vector: N 39; chi2 form B 7.72 (s 1.025); predicted halo 9.33 / 7.73 / 7.24 / 7.71 for M200 0.85 / 1.01 / 1.17 / 1.38e12 (best 7.24); Delta -0.48; p 1 / 1 -> LEVEL   [information: NFW with two parameters fitted to DR3, chi2 6.06]"}` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/lfl1_score.out` |
| canonical | vector labels (canonical) | `{"analysis": "SB1 self-built (Gaia DR4)", "value": "LEVEL"}` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/lfl1_score.out` |
| canonical | COMMON vector label (canonical) | `LEVEL` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/lfl1_score.out` |
| alt | vector lines (alt) | `{"analysis": "SB1 self-built (Gaia DR4)", "value": "  [alt] vector: N 39; chi2 form B 7.01 (s 0.988); predicted halo 9.33 / 7.73 / 7.24 / 7.71 for M200 0.85 / 1.01 / 1.17 / 1.38e12 (best 7.24); Delta +0.23; p 1 / 1 -> LEVEL   [information: NFW with two parameters fitted to DR3, chi2 6.06]"}` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/lfl1_score.out` |
| alt | vector labels (alt) | `{"analysis": "SB1 self-built (Gaia DR4)", "value": "LEVEL"}` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/lfl1_score.out` |
| alt | COMMON vector label (alt) | `LEVEL` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/lfl1_score.out` |
| none | K4 line of the SPM1 report, beside (A2.5; DR4MWA R7; absent for a published analysis) | `K4 median \|DR4 - DR3\| pmra 0.03354, pmdec 0.03513 mas/yr (< 0.1 each) -> PASS` | FILLED | `closure_2026_12_02/DR4BLK1_bulk_transport/spm1_dr4_report.out` |

Required beside it:
- If SB1 is the only analysis, the label carries "self-built only". (closure_2026_11_28/LFL1_like_for_like_milky_way/FROZEN_CRITERIA.md line 67; closure_2026_12_02/DR4MWA_milky_way_path_audit/AUDIT.md lines 96-102 (R5: lfl1_score.py never prints the words; add them by hand))
- "FORM B PREFERRED over the halo predicted in advance", never "confirmed" and never "LambdaCDM excluded" (closure_2026_11_28/LFL1_like_for_like_milky_way/FROZEN_CRITERIA.md line 77)
- "PREDICTED HALO PREFERRED" is printed with the same weight and is not softened. (closure_2026_11_28/LFL1_like_for_like_milky_way/FROZEN_CRITERIA.md line 79)
- LEVEL is a win for neither. (closure_2026_11_28/LFL1_like_for_like_milky_way/FROZEN_CRITERIA.md line 80)
- Printed beside the sealed label, never replaces it. (closure_2026_11_28/LFL1_like_for_like_milky_way/FROZEN_CRITERIA.md section 3; LFL1 lfl1_score.py header line; condensed, read the cited lines)
- Wherever an LFL1 label is reported, the sentence "inside 27 kpc the test cannot come out for form B" is not to be repeated. (closure_2026_12_02/DR4LFC1_lfl1_inner_reach_correction/CORRECTION.md lines 65-67; TASKS.md section 2b; condensed, read the cited lines)
- A tie (LEVEL / NOT DIAGNOSTIC / NO VERDICT) is a win for neither side. (inventory_milky_way.json standing_words; condensed, read the cited lines)
- If no error is found, the run goes ahead and K4's two values are printed beside every SB1 output. (closure_2026_11_25/SB1_self_built_dr4_curve/AMENDMENT_A2.md lines 76-77 (A2.5); closure_2026_12_02/DR4MWA_milky_way_path_audit/AUDIT.md lines 116-121 (R7: no script carries them; by hand))
- DR3 numbers are code-path tests, never results. (TASKS.md line 7; RELEASE_DAY_RUNBOOK_DR4.md section 4; condensed, read the cited lines)

By hand (no script produces these):
- add "self-built only" to every LFL1 label while SB1 is the only analysis (the script does not print it); needs: the label lines (closure_2026_12_02/DR4MWA_milky_way_path_audit/AUDIT.md lines 96-102 (R5))
- the parameter counts beside the label (form B 0; predicted halo 0 fitted, best of 4 masses; sealed rival 2 fitted to DR3); needs: inventory_milky_way.json MW21 like_for_like_note (TASKS.md row MW21 task)

**NEEDS LEAD:** What LFL1 can read inside 27 kpc is stated two ways in the record; the inventory's task says to record which reading stands (O7) before writing any sentence about it.
- reading: Inside 27 kpc the test cannot come out for form B (the gap reaches 6.6 canonical / 2.6 alt as the error goes to zero). (closure_2026_11_28/LFL1_like_for_like_milky_way/RESULT.md section 3; prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-28b_DR4_LIKE_FOR_LIKE.md lines 51-54; deposit DR4OC1 v1.2)
- reading: Inside 27 kpc the registered scorer can return FORM B PREFERRED, as well as LEVEL and PREDICTED HALO PREFERRED; for errors of the size registered for SB1 the same truth reads LEVEL. (closure_2026_12_02/DR4LFC1_lfl1_inner_reach_correction/CORRECTION.md lines 39-52; its owed deposit correction is the owner's act (lines 63-67))

## 14. MW22 (T1, Milky Way): FILLED
Status today: IN FORCE (scored; its own label)

| footing | field | label/value | state | source |
|---|---|---|---|---|
| canonical | scalar lines (canonical) | `{"analysis": "SB1 self-built (Gaia DR4)", "value": "  [canonical]   P2_Vc_R0: 229.1 +- 9.8; form B 217.6..234.7 (d 0.00); predicted halo 228.7..251.2 (d 0.00) -> LEVEL"}`<br>`{"analysis": "SB1 self-built (Gaia DR4)", "value": "  [canonical]   P2_V20: 202.5 +- 8.8; form B 193.9..204.8 (d 0.00); predicted halo 198.6..219.1 (d 0.00) -> LEVEL"}` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/lfl1_score.out` |
| canonical | scalar labels (canonical) | `{"analysis": "SB1 self-built (Gaia DR4)", "value": "LEVEL"}`<br>`{"analysis": "SB1 self-built (Gaia DR4)", "value": "LEVEL"}` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/lfl1_score.out` |
| canonical | COMMON scalar labels (canonical) | `{"P2_V20": "LEVEL", "P2_Vc_R0": "LEVEL"}` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/lfl1_score.out` |
| alt | scalar lines (alt) | `{"analysis": "SB1 self-built (Gaia DR4)", "value": "  [alt]   P2_Vc_R0: 229.1 +- 9.8; form B 222.9..240.0 (d 0.00); predicted halo 228.7..251.2 (d 0.00) -> LEVEL"}`<br>`{"analysis": "SB1 self-built (Gaia DR4)", "value": "  [alt]   P2_V20: 202.5 +- 8.8; form B 200.9..212.0 (d 0.00); predicted halo 198.6..219.1 (d 0.00) -> LEVEL"}` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/lfl1_score.out` |
| alt | scalar labels (alt) | `{"analysis": "SB1 self-built (Gaia DR4)", "value": "LEVEL"}`<br>`{"analysis": "SB1 self-built (Gaia DR4)", "value": "LEVEL"}` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/lfl1_score.out` |
| alt | COMMON scalar labels (alt) | `{"P2_V20": "LEVEL", "P2_Vc_R0": "LEVEL"}` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/lfl1_score.out` |
| none | K4 line of the SPM1 report, beside (A2.5; DR4MWA R7; absent for a published analysis) | `K4 median \|DR4 - DR3\| pmra 0.03354, pmdec 0.03513 mas/yr (< 0.1 each) -> PASS` | FILLED | `closure_2026_12_02/DR4BLK1_bulk_transport/spm1_dr4_report.out` |

Required beside it:
- If SB1 is the only analysis, the label carries "self-built only". (closure_2026_11_28/LFL1_like_for_like_milky_way/FROZEN_CRITERIA.md line 67; closure_2026_12_02/DR4MWA_milky_way_path_audit/AUDIT.md lines 96-102 (R5: lfl1_score.py never prints the words; add them by hand))
- "FORM B PREFERRED over the halo predicted in advance", never "confirmed" and never "LambdaCDM excluded" (closure_2026_11_28/LFL1_like_for_like_milky_way/FROZEN_CRITERIA.md line 77)
- "PREDICTED HALO PREFERRED" is printed with the same weight and is not softened. (closure_2026_11_28/LFL1_like_for_like_milky_way/FROZEN_CRITERIA.md line 79)
- LEVEL is a win for neither. (closure_2026_11_28/LFL1_like_for_like_milky_way/FROZEN_CRITERIA.md line 80)
- Printed beside the sealed label, never replaces it. (closure_2026_11_28/LFL1_like_for_like_milky_way/FROZEN_CRITERIA.md section 3; LFL1 lfl1_score.py header line; condensed, read the cited lines)
- Wherever an LFL1 label is reported, the sentence "inside 27 kpc the test cannot come out for form B" is not to be repeated. (closure_2026_12_02/DR4LFC1_lfl1_inner_reach_correction/CORRECTION.md lines 65-67; TASKS.md section 2b; condensed, read the cited lines)
- A tie (LEVEL / NOT DIAGNOSTIC / NO VERDICT) is a win for neither side. (inventory_milky_way.json standing_words; condensed, read the cited lines)
- DR3 numbers are code-path tests, never results. (TASKS.md line 7; RELEASE_DAY_RUNBOOK_DR4.md section 4; condensed, read the cited lines)

By hand (no script produces these):
- add "self-built only" by hand (as MW21); needs: the label lines (closure_2026_12_02/DR4MWA_milky_way_path_audit/AUDIT.md R5)
- 30-60 kpc rows: need a published halo-tracer analysis (SB1 stops at 27.5 kpc); needs: a published analysis (TASKS.md row MW22)

**NEEDS LEAD:** What LFL1 can read inside 27 kpc is stated two ways in the record; the inventory's task says to record which reading stands (O7) before writing any sentence about it.
- reading: Inside 27 kpc the test cannot come out for form B (the gap reaches 6.6 canonical / 2.6 alt as the error goes to zero). (closure_2026_11_28/LFL1_like_for_like_milky_way/RESULT.md section 3; prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-28b_DR4_LIKE_FOR_LIKE.md lines 51-54; deposit DR4OC1 v1.2)
- reading: Inside 27 kpc the registered scorer can return FORM B PREFERRED, as well as LEVEL and PREDICTED HALO PREFERRED; for errors of the size registered for SB1 the same truth reads LEVEL. (closure_2026_12_02/DR4LFC1_lfl1_inner_reach_correction/CORRECTION.md lines 39-52; its owed deposit correction is the owner's act (lines 63-67))

## 15. P9 (T1, wide binaries): FILLED
Status today: IN FORCE (row or information, no verdict weight)

| footing | field | label/value | state | source |
|---|---|---|---|---|
| none | CFG816's own label (primary_label) | `UNDECIDED` | FILLED | `campaign_fresh_gravity/CFG816_dr4_r_statistic_scoring/cfg816_r_dr4_results.json` |
| none | R (branches.primary.R) | `1.10325668267963` | FILLED | `campaign_fresh_gravity/CFG816_dr4_r_statistic_scoring/cfg816_r_dr4_results.json` |
| none | sigma_R (branches.primary.sigma_R) | `0.15904889727419658` | FILLED | `campaign_fresh_gravity/CFG816_dr4_r_statistic_scoring/cfg816_r_dr4_results.json` |
| none | N_R (branches.primary.N) | `435` | FILLED | `campaign_fresh_gravity/CFG816_dr4_r_statistic_scoring/cfg816_r_dr4_results.json` |
| none | primary branch class (branches.primary.cls) | `UNDECIDED` | FILLED | `campaign_fresh_gravity/CFG816_dr4_r_statistic_scoring/cfg816_r_dr4_results.json` |
| none | NSS-screened branch class (branches.NSS-screened.cls) | `UNDECIDED` | FILLED | `campaign_fresh_gravity/CFG816_dr4_r_statistic_scoring/cfg816_r_dr4_results.json` |
| none | PRIMARY LABEL line of the once-only run's stdout | `  PRIMARY LABEL: UNDECIDED   [KILLED = CFG740's stiffness construction only; Arms A/B/C and the settling model are scored by their own rows; the prereg gamma-hat is run separately]` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/G14_cfg816_r_dr4.out` |
| none | [R] line of the outcome map (the scorer's word) | `[R] CFG825 primary: R 1.1033  sigma_R 0.1590 (from N_R = 435 pairs entering R, N1)  -> UNDECIDED; a kill needs R >= 1.477; CONSISTENT is unreachable while sigma_R > 0.005` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` |
| none | [R] the scorer's word | `UNDECIDED` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` |
| none | [R] UNDECIDED fixed line | `[R] UNDECIDED is neither a kill nor a survival of CFG740 (10-21 kill line)` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` |

Required beside it:
- The R label quoted is CFG816's own, from the once-only run of cfg816_r.py (G14) under its frozen criteria. Where the word dr4_outcome_map.py recomputes differs (it prints KILLED where CFG816 prints CONTAMINATION-LIMITED), both are stated in the same sentence. R bears on CFG740's stiffness construction only and is never merged with the γ̂ rows. (dr4_push_2026_11_05/DP3_release_day/RELEASE_DAY_RUNBOOK_DR4.md lines 97-99 (Q3))
- "R = <R> ± <σ_R>, N_R <N>: CFG816's own label <label>" and, where different, "; the scorer's word is <word>" in the same sentence. Never merged with the γ̂ rows. (dr4_push_2026_11_05/DP3_release_day/RELEASE_DAY_RUNBOOK_DR4.md lines 129-130 (template))
- O12 marks own-pair-exempt pairs nss = 0 although they hold a DR4 non-single-star solution; with every flag 0 the NSS-screened branch equals the primary sample, so the CONTAMINATION-LIMITED route through that branch cannot trigger; only the f_tail route remains. (closure_2026_12_02/DR4WBA_wide_binary_chain_audit/AUDIT.md lines 119-126 (R5); TASKS.md section 2a step G14; condensed, read the cited lines)
- Once only: cfg816_r.py --dr4 refuses a second run; any later change is a Departure. (dr4_push_2026_11_05/DP3_release_day/RELEASE_DAY_RUNBOOK_DR4.md step G14; condensed, read the cited lines)

## 16. S6 (T1, wide binaries): FILLED
Status today: IN FORCE (row or information, no verdict weight)

| footing | field | label/value | state | source |
|---|---|---|---|---|
| none | CFG816's own label (primary_label) | `UNDECIDED` | FILLED | `campaign_fresh_gravity/CFG816_dr4_r_statistic_scoring/cfg816_r_dr4_results.json` |
| none | R (branches.primary.R) | `1.10325668267963` | FILLED | `campaign_fresh_gravity/CFG816_dr4_r_statistic_scoring/cfg816_r_dr4_results.json` |
| none | sigma_R (branches.primary.sigma_R) | `0.15904889727419658` | FILLED | `campaign_fresh_gravity/CFG816_dr4_r_statistic_scoring/cfg816_r_dr4_results.json` |
| none | N_R (branches.primary.N) | `435` | FILLED | `campaign_fresh_gravity/CFG816_dr4_r_statistic_scoring/cfg816_r_dr4_results.json` |
| none | [R] the scorer's word | `UNDECIDED` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` |
| none | N7 fixed line | `  N7: CFG740 falsifier 1 beyond ~37 kAU and falsifier 2 (log-slope 2) are NOT scored (no registered statistic)` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` |

Required beside it:
- The R label quoted is CFG816's own, from the once-only run of cfg816_r.py (G14) under its frozen criteria. Where the word dr4_outcome_map.py recomputes differs (it prints KILLED where CFG816 prints CONTAMINATION-LIMITED), both are stated in the same sentence. R bears on CFG740's stiffness construction only and is never merged with the γ̂ rows. (dr4_push_2026_11_05/DP3_release_day/RELEASE_DAY_RUNBOOK_DR4.md lines 97-99 (Q3))
- N7: CFG740 falsifier 1 beyond ~37 kAU and falsifier 2 (log-slope 2) are NOT scored (no registered statistic) (dr4_push_2026_11_05/DP3_release_day/dr4_outcome_map.py (printed fixed line))
- O12 marks own-pair-exempt pairs nss = 0 although they hold a DR4 non-single-star solution; with every flag 0 the NSS-screened branch equals the primary sample, so the CONTAMINATION-LIMITED route through that branch cannot trigger; only the f_tail route remains. (closure_2026_12_02/DR4WBA_wide_binary_chain_audit/AUDIT.md lines 119-126 (R5); TASKS.md section 2a step G14; condensed, read the cited lines)

## 17. P3 (T2, wide binaries): FILLED
Status today: IN FORCE (row or information, no verdict weight)

| footing | field | label/value | state | source |
|---|---|---|---|---|
| canonical | D2 rows: edges and distances (canonical) | `[canonical] D2 rows (Arm A anchor 1.1614): law-first excluded if gamma-hat <= 0.9727; screened excluded if >= 1.1887; sub-Newton if <= 0.8113; distances (g-1)/sigma +2.19, (anchor-g)/sigma +0.38; gate PASS` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` |
| canonical | information only, g_ext primary (canonical) | `[canonical] information only, g_ext primary 1.778e-10 m/s^2: A3 AQUAL anchor 1.1667 -> UNDECIDED (law-first edge 0.9779, (anchor-g)/sigma +0.46)` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` |
| canonical | information only, g_ext alternative (canonical) | `[canonical] information only, g_ext alternative 2.078e-10 m/s^2: A3 AQUAL anchor 1.1448 -> UNDECIDED (law-first edge 0.9561, (anchor-g)/sigma +0.12)` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` |
| canonical | Arm A distance line [7(e)] Amdt 10 (canonical) | `    [7(e)] IN FORCE (Amdt 10, MG arm, BAND): canonical 1.1614 = -0.50 / top 1.1814 = -0.92; alt 1.1917 = -1.14 / top 1.2267 = -1.88 sigma_fit (distances to ALL FOUR anchors per Amdt 10(b))` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/pipeline_dr4_fitlines.out` |
| alt | D2 rows: edges and distances (alt) | `[alt] D2 rows (Arm A anchor 1.1917): law-first excluded if gamma-hat <= 1.0201; screened excluded if >= 1.1716; sub-Newton if <= 0.8284; distances (g-1)/sigma +2.75, (anchor-g)/sigma +0.60; gate PASS` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` |
| alt | information only, g_ext primary (alt) | `[alt] information only, g_ext primary 1.778e-10 m/s^2: A3 AQUAL anchor 1.1986 -> UNDECIDED (law-first edge 1.0270, (anchor-g)/sigma +0.72)` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` |
| alt | information only, g_ext alternative (alt) | `[alt] information only, g_ext alternative 2.078e-10 m/s^2: A3 AQUAL anchor 1.1730 -> UNDECIDED (law-first edge 1.0014, (anchor-g)/sigma +0.27)` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` |
| alt | Arm A distance line [7(e)] Amdt 10 (alt) | `    [7(e)] IN FORCE (Amdt 10, MG arm, BAND): canonical 1.1614 = -0.08 / top 1.1814 = -0.49; alt 1.1917 = -0.70 / top 1.2267 = -1.42 sigma_fit (distances to ALL FOUR anchors per Amdt 10(b))` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/pipeline_dr4_fitlines.out` |
| none | splits, as printed | `  no split` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` |

Required beside it:
- Its floor (1.1614 / 1.1917) is the law-first anchor of the D2 rows (11-05 D2 (a)); the A3 AQUAL anchors are information only and a differing reading is printed as an "information split" (D2(a) keeps the Arm A rows; no verdict weight). (dr4_push_2026_11_05/DP3_release_day/dr4_outcome_map.py lines 26-31, 128-131; inventory_wide_binaries.json P3; condensed, read the cited lines)

## 18. P4 (T2, wide binaries): FILLED
Status today: IN FORCE (row or information, no verdict weight)

| footing | field | label/value | state | source |
|---|---|---|---|---|
| canonical | Arm B distance line [7(e)] Amdt 12 (canonical) | `    [7(e)] IN FORCE (Amdt 12, ARM B corrected, CARRIER reading): prediction 1.0000 +- 0.0025 (both footings) = +2.89 sigma_fit; sunward-gate-only 1.0025 +- 0.0037.  Arm B is NOT a testable arm (Amdt 12(g)) -- reported, not scored` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/pipeline_dr4_fitlines.out` |
| alt | Arm B distance line [7(e)] Amdt 12 (alt) | `    [7(e)] IN FORCE (Amdt 12, ARM B corrected, CARRIER reading): prediction 1.0000 +- 0.0025 (both footings) = +3.23 sigma_fit; sunward-gate-only 1.0025 +- 0.0037.  Arm B is NOT a testable arm (Amdt 12(g)) -- reported, not scored` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/pipeline_dr4_fitlines.out` |
| canonical | registered thresholds line (canonical) | `    [7(e)] registered thresholds (quoted, not applied as a verdict): Arm B killed from above at >= 1.084 (Amdt 12(d); gamma_hat - 1.084 = +1.13 sigma_fit); Arm A falsified below 1.056 (Amdt 11(d); gamma_hat - 1.056 = +1.72 sigma_fit)` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/pipeline_dr4_fitlines.out` |
| alt | registered thresholds line (alt) | `    [7(e)] registered thresholds (quoted, not applied as a verdict): Arm B killed from above at >= 1.084 (Amdt 12(d); gamma_hat - 1.084 = +1.51 sigma_fit); Arm A falsified below 1.056 (Amdt 11(d); gamma_hat - 1.056 = +2.08 sigma_fit)` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/pipeline_dr4_fitlines.out` |

Required beside it:
- Arm B is NOT a testable arm (Amdt 12(g)) -- reported, not scored. (wide_binary_pipeline.py printed [7(e)] line (pipeline_*_fitlines.out); condensed, read the cited lines)

## 19. P5 (T2, wide binaries): FILLED
Status today: IN FORCE (row or information, no verdict weight)

| footing | field | label/value | state | source |
|---|---|---|---|---|
| canonical | [ArmC] line (canonical) | `[ArmC] canonical: raw gamma_hat = 1.1375, sigma_fit = 0.0475, sigma_tot = sqrt(sigma_fit^2 + 0.02^2) = 0.0515; z_C = (gamma_hat - 1.000)/sigma_tot = +2.67; Arm C row by the operative z-rule: 2 <= z_C < 3 (disfavoured, not a kill); illustrative-edge interval (sigma_tot 0.028): 1.084-1.23` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/arm_c_dr4.out` |
| canonical | Arm C row (canonical) | `2 <= z_C < 3 (disfavoured, not a kill)` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/arm_c_dr4.out` |
| alt | [ArmC] line (alt) | `[ArmC] alt: raw gamma_hat = 1.1575, sigma_fit = 0.0487, sigma_tot = sqrt(sigma_fit^2 + 0.02^2) = 0.0526; z_C = (gamma_hat - 1.000)/sigma_tot = +2.99; Arm C row by the operative z-rule: 2 <= z_C < 3 (disfavoured, not a kill); illustrative-edge interval (sigma_tot 0.028): 1.084-1.23` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/arm_c_dr4.out` |
| alt | Arm C row (alt) | `2 <= z_C < 3 (disfavoured, not a kill)` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/arm_c_dr4.out` |
| none | [ArmC] Amendment 21 line | `[ArmC] Amendment 21: the settling working model's gamma = 1.000 is scored on these same Arm C rows; a Newtonian result is survival only, never confirmation (read the amendment text for its full rule)` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/arm_c_dr4.out` |

Required beside it:
- The settling-model rows (Arm C, A21) are printed beside it as information; where they disagree with the headline both are stated in the same sentence. (dr4_push_2026_11_05/DP3_release_day/RELEASE_DAY_RUNBOOK_DR4.md lines 101-102)
- The §1.5 stability requirements are reported beside the verdict with no verdict weight; if they fail, that is said in the same sentence as the verdict. (dr4_push_2026_11_05/DP3_release_day/RELEASE_DAY_RUNBOOK_DR4.md lines 102-103)
- A Newton-side reading is survival for v3s and for form B on this row, never confirmation. (prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-15_DR4_FORM_B_READING.md line 37 (CQ2 SEALED_PREDICTION.md lines 38-39: V3S vs Newton NOT SEPARABLE))

By hand (no script produces these):
- evaluate the section 1.5 stability requirements by hand; needs: pipeline log and the G10 ladder shifts, the NSS-off rung (TASKS.md row P5 task)

## 20. P8 (T2, wide binaries): FILLED
Status today: IN FORCE (row or information, no verdict weight)

| footing | field | label/value | state | source |
|---|---|---|---|---|
| none | [ArmC] Amendment 21 line | `[ArmC] Amendment 21: the settling working model's gamma = 1.000 is scored on these same Arm C rows; a Newtonian result is survival only, never confirmation (read the amendment text for its full rule)` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/arm_c_dr4.out` |
| canonical | Arm C row (canonical) | `2 <= z_C < 3 (disfavoured, not a kill)` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/arm_c_dr4.out` |
| alt | Arm C row (alt) | `2 <= z_C < 3 (disfavoured, not a kill)` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/arm_c_dr4.out` |

Required beside it:
- Amendment 21: a Newtonian result is survival only, never confirmation. (prep_2026/gaia_dr4_prep/dr4_ready_1/arm_c_rows.py printed [ArmC] Amendment 21 line; condensed, read the cited lines)
- The settling-model rows (Arm C, A21) are printed beside it as information; where they disagree with the headline both are stated in the same sentence. (dr4_push_2026_11_05/DP3_release_day/RELEASE_DAY_RUNBOOK_DR4.md lines 101-102)

By hand (no script produces these):
- one sentence with P5; needs: row P5 (TASKS.md row P8)

## 21. P6 (T2, wide binaries): FILLED
Status today: IN FORCE (row or information, no verdict weight)

| footing | field | label/value | state | source |
|---|---|---|---|---|
| canonical | [A14] distance line (canonical) | `[A14] canonical: raw gamma_hat = 1.1375, sigma_fit = 0.0475; distance to the chain ceiling 1.0725 = +1.37 sigma_fit = +2.32 sigma_tot (0.028); to the row edge 1.157 = -0.70 sigma_tot; Amendment 14(d) interval: 1.0725 - 1.157` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/amdt14_dr4.out` |
| canonical | [A14] GRID-EDGE lines (canonical) | *NO MATCH (allowed)* | NO MATCH (allowed) | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/amdt14_dr4.out` |
| alt | [A14] distance line (alt) | `[A14] alt: raw gamma_hat = 1.1575, sigma_fit = 0.0487; distance to the chain ceiling 1.09 = +1.39 sigma_fit = +2.41 sigma_tot (0.028); to the row edge 1.174 = -0.59 sigma_tot; Amendment 14(d) interval: 1.09 - 1.174` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/amdt14_dr4.out` |
| alt | [A14] GRID-EDGE lines (alt) | *NO MATCH (allowed)* | NO MATCH (allowed) | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/amdt14_dr4.out` |
| none | [A14] distances-only line | `[A14] distances only; no verdict word (Amendment 7(e)); the stability requirements of the >= row are not evaluated here` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/amdt14_dr4.out` |

Required beside it:
- Distances only; no verdict word (Amendment 7(e)); the stability requirements of the >= row are not evaluated here. (prep_2026/gaia_dr4_prep/dr4_ready_1/amdt14_distances.py printed line; condensed, read the cited lines)

## 22. P7 (T2, wide binaries): FILLED
Status today: IN FORCE (row or information, no verdict weight)

| footing | field | label/value | state | source |
|---|---|---|---|---|
| canonical | [A20] line (canonical) | `[A20] canonical: anisotropy split MEASURABLE (neither orientation fit on a grid edge) -- report the pipeline's [aniso] line as registered (Amendments 2(f), 3(c), 8(f), 11(d2))` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/amdt14_dr4.out` |
| canonical | [A20] word (canonical) | `MEASURABLE` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/amdt14_dr4.out` |
| canonical | [aniso] line (canonical) | `  [aniso] catalog [a0 canonical]: gamma_perp - gamma_par = +0.2075 +- 0.0885 (+2.34 sigma).  PRE-DECLARED SIGN: POSITIVE (perpendicular larger).` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/pipeline_dr4.log` |
| alt | [A20] line (alt) | `[A20] alt: anisotropy split MEASURABLE (neither orientation fit on a grid edge) -- report the pipeline's [aniso] line as registered (Amendments 2(f), 3(c), 8(f), 11(d2))` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/amdt14_dr4.out` |
| alt | [A20] word (alt) | `MEASURABLE` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/amdt14_dr4.out` |
| alt | [aniso] line (alt) | `  [aniso] catalog [a0 alt footing]: gamma_perp - gamma_par = +0.1075 +- 0.0911 (+1.18 sigma).  PRE-DECLARED SIGN: POSITIVE (perpendicular larger).` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/pipeline_dr4.log` |

Required beside it:
- The [aniso] split is quoted only where Amendment 20 calls it measurable. (dr4_push_2026_11_05/DP3_release_day/RELEASE_DAY_RUNBOOK_DR4.md lines 136-137; condensed, read the cited lines)
- MEASURABLE -> reported as registered; NOT MEASURABLE -> 'NOT QUOTED', stating which fit sat on which edge. (inventory_wide_binaries.json P7; condensed, read the cited lines)

## 23. S3 (T2, wide binaries): FILLED
Status today: IN FORCE (row or information, no verdict weight)

| footing | field | label/value | state | source |
|---|---|---|---|---|
| canonical | D2 rows: edges and distances (canonical) | `[canonical] D2 rows (Arm A anchor 1.1614): law-first excluded if gamma-hat <= 0.9727; screened excluded if >= 1.1887; sub-Newton if <= 0.8113; distances (g-1)/sigma +2.19, (anchor-g)/sigma +0.38; gate PASS` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` |
| alt | D2 rows: edges and distances (alt) | `[alt] D2 rows (Arm A anchor 1.1917): law-first excluded if gamma-hat <= 1.0201; screened excluded if >= 1.1716; sub-Newton if <= 0.8284; distances (g-1)/sigma +2.75, (anchor-g)/sigma +0.60; gate PASS` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` |
| none | frozen rows line | `  frozen rows: Newton 1.000; law-first anchor = Arm A floor (canonical 1.1614, alt 1.1917); guard > 1.23; gate sigma_sys(b) < 0.048 / 0.058; sigma = sqrt(sigma_fit^2 + sigma_sys^2); 3 sigma` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` |

Required beside it:
- Quote the edges the scorer prints at DR4's N and sigma_sys(b). (TASKS.md row S3 task; condensed, read the cited lines)

## 24. S4 (T2, wide binaries): FILLED
Status today: IN FORCE (row or information, no verdict weight)

| footing | field | label/value | state | source |
|---|---|---|---|---|
| canonical | information only: CW1 / D2 sec 4 / FN6 (canonical) | `[canonical] information only: bare law CW1 1.149 +- 0.027; D2 sec 4 QUMOND 1.175 / 1.151; FN6 window 1.00-1.04 (p <= 0.4); Newton reference 1.000 exactly (D3(a)); pipeline Newton draws are information` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` |
| alt | information only: CW1 / D2 sec 4 / FN6 (alt) | `[alt] information only: bare law CW1 1.208 +- 0.007; D2 sec 4 QUMOND 1.210 / 1.182; FN6 alt p 0.45 1.13-1.21; Newton reference 1.000 exactly (D3(a)); pipeline Newton draws are information` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` |

Required beside it:
- Information only. (TASKS.md row S4; condensed, read the cited lines)

## 25. S5 (T2, wide binaries): FILLED
Status today: IN FORCE (row or information, no verdict weight)

| footing | field | label/value | state | source |
|---|---|---|---|---|
| canonical | information only: CW1 / D2 sec 4 / FN6 (canonical) | `[canonical] information only: bare law CW1 1.149 +- 0.027; D2 sec 4 QUMOND 1.175 / 1.151; FN6 window 1.00-1.04 (p <= 0.4); Newton reference 1.000 exactly (D3(a)); pipeline Newton draws are information` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` |
| alt | information only: CW1 / D2 sec 4 / FN6 (alt) | `[alt] information only: bare law CW1 1.208 +- 0.007; D2 sec 4 QUMOND 1.210 / 1.182; FN6 alt p 0.45 1.13-1.21; Newton reference 1.000 exactly (D3(a)); pipeline Newton draws are information` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` |

Required beside it:
- Information only. (TASKS.md row S5; condensed, read the cited lines)

By hand (no script produces these):
- optionally FN6's EXCLUDED test by hand from its own rule, labelled information; needs: FN6's rule (TASKS.md row S5 task)

## 26. W4 (T2, wide binaries): WAITING
Status today: IN FORCE (row or information, no verdict weight)

| footing | field | label/value | state | source |
|---|---|---|---|---|
| canonical | branch line (canonical) | *WAITING* | WAITING | `(not given: --branch-out)` |
| canonical | branch (canonical) | *WAITING* | WAITING | `(not given: --branch-out)` |
| alt | branch line (alt) | *WAITING* | WAITING | `(not given: --branch-out)` |
| alt | branch (alt) | *WAITING* | WAITING | `(not given: --branch-out)` |

Required beside it:
- A branch name is not a verdict and never a success for the framework. (closure_2026_11_25/DR4BR1_outcome_branch_registry/dr4br1_name.py line 136)

By hand (no script produces these):
- run dp8_sepbins.py on nss_off_rung_dr4.csv, then dr4br1_name.py with both sepbins files and the rung gamma-hat; needs: O15 JSON, O16 sepbins, the rung (TASKS.md row W4 task)

## 27. W5 (T2, wide binaries): FILLED
Status today: IN FORCE (row or information, no verdict weight)

| footing | field | label/value | state | source |
|---|---|---|---|---|
| none | sepbins header line | `Amendment 14(c) separation-resolved statistic (DR4, report-only (Amendment 14(c); decision 2026-11-15b Q8)), report-only; catalogue wide_binaries_dr4.csv (7,416 pairs, sha256 43badf73ec687097); model population 716,117; boot 100, seed 5` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/sepbins_dr4.out` |
| none | r_b table rows (footing-free) | `  s_proj    2-   3 kAU  n   2286  r_b +0.0310 +- 0.0164`<br>`  s_proj    3-   5 kAU  n   2215  r_b +0.0291 +- 0.0155`<br>`  s_proj    5-   7 kAU  n   1052  r_b +0.0810 +- 0.0254`<br>`  s_proj    7-  10 kAU  n    846  r_b +0.0627 +- 0.0280`<br>`  s_proj   10-  15 kAU  n    619  r_b +0.0726 +- 0.0401`<br>`  s_proj   15-  20 kAU  n    262  r_b +0.0494 +- 0.0643`<br>`  s_proj   20-  30 kAU  n    136  r_b +0.1035 +- 0.0839` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/sepbins_dr4.out` |
| none | sepbins_status.txt | `RUN (report-only; cannot change a label)` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/sepbins_status.txt` |

Required beside it:
- Amendment 14(c) separation-resolved statistic: <RUN, report-only, r_b table> or <NOT RUN, reason>; it reads no label output and cannot change a label. (dr4_push_2026_11_05/DP3_release_day/RELEASE_DAY_RUNBOOK_DR4.md lines 132-133 and step O16; condensed, read the cited lines)

## 28. W8 (T2, wide binaries): FILLED
Status today: IN FORCE (row or information, no verdict weight)

| footing | field | label/value | state | source |
|---|---|---|---|---|
| canonical | seed label line (canonical) | `  canonical: not seed-sensitive at the edges of the table; primary gamma-hat 1.1175, sigma_fit 0.0450, sigma_tot 0.0492, sigma_build 0.0096; width 0.0135 set by 0.3 sigma_fit; K = 50` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/G10_seed_label.out` |
| canonical | seed label (canonical) | `not seed-sensitive at the edges of the table` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/G10_seed_label.out` |
| canonical | stability word (canonical) | `stable`<br>`stable`<br>`seed-sensitive`<br>`stable` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/G10_seed_label.out` |
| alt | seed label line (alt) | `  alt      : seed-sensitive; primary gamma-hat 1.1200, sigma_fit 0.0437, sigma_tot 0.0481, sigma_build 0.0090; width 0.0131 set by 0.3 sigma_fit; K = 50` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/G10_seed_label.out` |
| alt | seed label (alt) | `seed-sensitive` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/G10_seed_label.out` |
| alt | stability word (alt) | `stable`<br>`stable`<br>`seed-sensitive`<br>`stable` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/G10_seed_label.out` |

Required beside it:
- sigma_build is reported only; it enters sigma_sys(g2) per A3. (inventory_wide_binaries.json W8; condensed, read the cited lines)

By hand (no script produces these):
- A18(c)'s confirmation sweep (K_F 3-10 full rebuilds) and fit-only control: not found as wrapper steps; needs: a by-hand run, if any (TASKS.md row W8 task)

## 29. W9 (T2, wide binaries): BY HAND
Status today: IN FORCE (row or information, no verdict weight)

Required beside it:
- Owner 12-02b: 'A, every table' (16 counted tables); the six-table set kept as reported variant A17_six_tables. (prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-02b_DR4_CUT12_ADDENDUM.md; condensed, read the cited lines)

By hand (no script produces these):
- the A17(c) report and the SELECT DISTINCT check of the resolved-pair type strings; needs: G5 id files, G6/G8 A17 reports (G6_a17.json, G8_a17.json) (TASKS.md row W9 task; closure_2026_12_02/DR4G1A_g1_blind_audit/AUDIT.md R3)

**NEEDS LEAD:** The recorded GO G5 names the six Amendment 17 tables; decision 12-02b counts sixteen. Whether GO G5 covers the wider fetch is owner decision 1.
- reading: GO G5 2026-12-01: ... the 6 Amendment 17 counted nss_* tables + all_source_flags non_single_star join ... (dr4_push_2026_11_05/DP3_release_day/OWNER_APPROVAL_DR4.md line 17)
- reading: A17_primary counts 16 tables (the owner's 'A, every table'). (prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-02b_DR4_CUT12_ADDENDUM.md; TASKS.md section 3 item 1)

## 30. W10 (T2, wide binaries): BY HAND
Status today: IN FORCE (row or information, no verdict weight)

Required beside it:
- Reported sample variants, never substituted. (dr4_push_2026_11_05/DP3_release_day/RELEASE_DAY_RUNBOOK_DR4.md lines 70-71; condensed, read the cited lines)

By hand (no script produces these):
- A15(c) all_source base; A16(a) extinction for cut 9; A16(b) orbit-aware cut 13 and its three counts; the four cut-12 readings: run by hand after G8 or record each as not run; needs: G3-G8 products (TASKS.md row W10; section 2a 'by hand')

## 31. W7 (T2, wide binaries): WAITING
Status today: IN FORCE (row or information, no verdict weight)

| footing | field | label/value | state | source |
|---|---|---|---|---|
| canonical | veto rows (canonical) | *WAITING* | WAITING | `(not given: --vet1-out)` |
| canonical | reference row P (canonical) | *WAITING* | WAITING | `(not given: --vet1-out)` |
| alt | veto rows (alt) | *WAITING* | WAITING | `(not given: --vet1-out)` |
| alt | reference row P (alt) | *WAITING* | WAITING | `(not given: --vet1-out)` |
| none | NOT RUN / NOT EVALUABLE rows | *WAITING* | WAITING | `(not given: --vet1-out)` |

Required beside it:
- VET1 has no verdict weight for any theory; the headline for form B on DR4 wide binaries stays the 11-05 reading. K2 has not run and V1 has no reading (NEEDS OWNER), so no VET1 row is to be printed on DR4 yet. (closure_2026_12_01/VET1_dr4_information_vetoes/RESULT.md lines 4-16; condensed, read the cited lines)

By hand (no script produces these):
- owner: GO VET1 DR3 then K2; V1's reading; GO VET1 after G8; then vet1_rows.py on DR4; needs: owner decisions 5 and 6 (TASKS.md section 3 items 5-6)

## 32. W3 (T2, wide binaries): WAITING
Status today: IN FORCE (row or information, no verdict weight)
Note: This row applies only if the chain stops at G11S / O12; WAITING is expected otherwise.

| footing | field | label/value | state | source |
|---|---|---|---|---|
| canonical | stopped-chain branch word (canonical) | *WAITING* | WAITING | `(not given: --stopped-out)` |
| canonical | stopped-chain per-label lines (canonical) | *WAITING* | WAITING | `(not given: --stopped-out)` |
| alt | stopped-chain branch word (alt) | *WAITING* | WAITING | `(not given: --stopped-out)` |
| alt | stopped-chain per-label lines (alt) | *WAITING* | WAITING | `(not given: --stopped-out)` |

Required beside it:
- Only if the chain stops at G11S/O12: O15 not run, word UNDECIDED; run the four by-hand steps and log Departures. (TASKS.md row W3; closure_2026_11_28/DR4LP1_last_predata_items/dr4lp1_name_stopped.py docstring; condensed, read the cited lines)
- A branch name is not a verdict and never a success for the framework. (closure_2026_11_25/DR4BR1_outcome_branch_registry/dr4br1_name.py line 136)
- If the seed-mean entry or the NSS-off rung is not available, sigma_sys(b) is not computed with any substitute; the D2-row word for v3s and form B is UNDECIDED on each footing. (prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-24_DR4_SEED_MEAN_FALLBACK.md; prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-01_DR4_NSS_OFF_RUNG_NOT_BUILT.md; TASKS.md row W2; condensed, read the cited lines)

## 33. MW17 (T2, Milky Way): FILLED
Status today: IN FORCE (information, no verdict weight)

| footing | field | label/value | state | source |
|---|---|---|---|---|
| none | disc sample line (A2.7 variant) | `disc sample: 32244 (Ou+24: 33,335)` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/a2_7_single/sb1_dr4_single.out` |
| none | bins line (A2.7 variant) | `bins 41; <v_R^2> scale length inf kpc (Ou+24 ~25)` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/a2_7_single/sb1_dr4_single.out` |

Required beside it:
- A2.7 variant: information, no verdict weight; run from a copy (the script writes sb1_dr4.* next to itself). (TASKS.md row MW17; SPM1 README.md lines 35-36; condensed, read the cited lines)

## 34. MW18 (T2, Milky Way): FILLED
Status today: IN FORCE (information, no verdict weight)

| footing | field | label/value | state | source |
|---|---|---|---|---|
| canonical | random-only: per-analysis label P2_vector (canonical) | `{"analysis": "SB1 self-built (Gaia DR4), random errors only (A2.8 variant, no weight)", "value": "NOT DIAGNOSTIC"}` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/mwb1_score_random_only.out` |
| canonical | random-only: COMMON label P2_vector (canonical) | `NOT DIAGNOSTIC` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/mwb1_score_random_only.out` |
| alt | random-only: per-analysis label P2_vector (alt) | `{"analysis": "SB1 self-built (Gaia DR4), random errors only (A2.8 variant, no weight)", "value": "NOT DIAGNOSTIC"}` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/mwb1_score_random_only.out` |
| alt | random-only: COMMON label P2_vector (alt) | `NOT DIAGNOSTIC` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/mwb1_score_random_only.out` |
| canonical | random-only: vector lines (canonical) | `{"analysis": "SB1 self-built (Gaia DR4), random errors only (A2.8 variant, no weight)", "value": "  [canonical] vector: N 39; chi2 form B 27.03 (s 0.998); predicted halo 30.16 / 26.89 / 26.48 / 28.64 for M200 0.85 / 1.01 / 1.17 / 1.38e12 (best 26.48); Delta -0.55; p 0.926 / 0.937 -> LEVEL   [information: NFW with two parameters fitted to DR3, chi2 21.41]"}` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/lfl1_score_random_only.out` |
| canonical | random-only: vector labels (canonical) | `{"analysis": "SB1 self-built (Gaia DR4), random errors only (A2.8 variant, no weight)", "value": "LEVEL"}` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/lfl1_score_random_only.out` |
| canonical | random-only: COMMON vector label (canonical) | `LEVEL` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/lfl1_score_random_only.out` |
| alt | random-only: vector lines (alt) | `{"analysis": "SB1 self-built (Gaia DR4), random errors only (A2.8 variant, no weight)", "value": "  [alt] vector: N 39; chi2 form B 26.99 (s 1.018); predicted halo 30.16 / 26.89 / 26.48 / 28.64 for M200 0.85 / 1.01 / 1.17 / 1.38e12 (best 26.48); Delta -0.51; p 0.927 / 0.937 -> LEVEL   [information: NFW with two parameters fitted to DR3, chi2 21.41]"}` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/lfl1_score_random_only.out` |
| alt | random-only: vector labels (alt) | `{"analysis": "SB1 self-built (Gaia DR4), random errors only (A2.8 variant, no weight)", "value": "LEVEL"}` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/lfl1_score_random_only.out` |
| alt | random-only: COMMON vector label (alt) | `LEVEL` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/lfl1_score_random_only.out` |

Required beside it:
- Printed beside the scored run. It decides nothing; never passed in the same --score call as the scored file. (closure_2026_11_25/SB1_self_built_dr4_curve/AMENDMENT_A2.md A2.8; inventory_milky_way.json MW18; condensed, read the cited lines)

## 35. MW23 (T2, Milky Way): STATUS ONLY
Status today: IN FORCE (information, no verdict weight) outside LFL1; inside LFL1 see MW21
Status sentence: Information, no verdict weight outside LFL1; show the deposited 1.17e12 curve and the DR3 table beside P2 / P5 scores if shown at all; nothing else. (TASKS.md row MW23; inventory_milky_way.json MW23)

## 36. MW24 (T2, Milky Way): STATUS ONLY
Status today: IN FORCE (information, no verdict weight)
Status sentence: Waits on a published DR4 escape-speed analysis with a stated outer radius (none on release day); if one appears, report it beside the table as post hoc information. (TASKS.md row MW24; DR4LIT1 3(c))

## 37. S7 (T2, wide binaries): BY HAND
Status today: IN FORCE (row or information, no verdict weight)

| footing | field | label/value | state | source |
|---|---|---|---|---|
| canonical | catalog fit line (canonical) | `  catalog [a0 canonical]             gamma_inf = 1.1375 +- 0.0475  (chi2/bin=1.16, bins=6, kappa=0.9932)` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/pipeline_dr4_fitlines.out` |
| alt | catalog fit line (alt) | `  catalog [a0 alt footing]           gamma_inf = 1.1575 +- 0.0487  (chi2/bin=0.39, bins=7, kappa=0.9872)` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/pipeline_dr4_fitlines.out` |

Required beside it:
- The September ridge rows (matrix row 1 / G088 / G165 / Z03, G018, E6 / E7) are information rows, not scored for the adopted theory; dr4_scorer.py is not run. One sentence each: what the pooled γ̂ shows against the row's own level band, as far as a pooled number can; which identification the row belongs to; that the period-separation part was not evaluated. A fail of an earlier identification is recorded as a fail. (dr4_push_2026_11_05/DP3_release_day/RELEASE_DAY_RUNBOOK_DR4.md lines 104-107 (Q7))

By hand (no script produces these):
- write the Q7 sentence (G018); needs: O9 gamma-hat (TASKS.md row S7)

## 38. S8 (T2, wide binaries): BY HAND
Status today: IN FORCE (row or information, no verdict weight)

| footing | field | label/value | state | source |
|---|---|---|---|---|
| canonical | catalog fit line (canonical) | `  catalog [a0 canonical]             gamma_inf = 1.1375 +- 0.0475  (chi2/bin=1.16, bins=6, kappa=0.9932)` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/pipeline_dr4_fitlines.out` |
| alt | catalog fit line (alt) | `  catalog [a0 alt footing]           gamma_inf = 1.1575 +- 0.0487  (chi2/bin=0.39, bins=7, kappa=0.9872)` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/pipeline_dr4_fitlines.out` |

Required beside it:
- The September ridge rows (matrix row 1 / G088 / G165 / Z03, G018, E6 / E7) are information rows, not scored for the adopted theory; dr4_scorer.py is not run. One sentence each: what the pooled γ̂ shows against the row's own level band, as far as a pooled number can; which identification the row belongs to; that the period-separation part was not evaluated. A fail of an earlier identification is recorded as a fail. (dr4_push_2026_11_05/DP3_release_day/RELEASE_DAY_RUNBOOK_DR4.md lines 104-107 (Q7))

By hand (no script produces these):
- write the Q7 sentence (matrix row 1; mention S9 beside it until the owner places S9); needs: O9 gamma-hat (TASKS.md rows S8, S9)

## 39. S10 (T2, wide binaries): BY HAND
Status today: NOT A REGISTRATION

| footing | field | label/value | state | source |
|---|---|---|---|---|
| canonical | catalog fit line (canonical) | `  catalog [a0 canonical]             gamma_inf = 1.1375 +- 0.0475  (chi2/bin=1.16, bins=6, kappa=0.9932)` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/pipeline_dr4_fitlines.out` |
| alt | catalog fit line (alt) | `  catalog [a0 alt footing]           gamma_inf = 1.1575 +- 0.0487  (chi2/bin=0.39, bins=7, kappa=0.9872)` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/pipeline_dr4_fitlines.out` |

Required beside it:
- The September ridge rows (matrix row 1 / G088 / G165 / Z03, G018, E6 / E7) are information rows, not scored for the adopted theory; dr4_scorer.py is not run. One sentence each: what the pooled γ̂ shows against the row's own level band, as far as a pooled number can; which identification the row belongs to; that the period-separation part was not evaluated. A fail of an earlier identification is recorded as a fail. (dr4_push_2026_11_05/DP3_release_day/RELEASE_DAY_RUNBOOK_DR4.md lines 104-107 (Q7))
- Not a registration by its own record. (TASKS.md row S10; condensed, read the cited lines)

By hand (no script produces these):
- include in the Q7 sentence; needs: O9 gamma-hat (TASKS.md row S10)

## 40. S11 (T2, wide binaries): STATUS ONLY
Status today: IN FORCE (row or information, no verdict weight)
Status sentence: KT20: 'PREDICTION, nothing graded'; none on the day; at most one information sentence. (TASKS.md row S11)

## 41. W6 (T2, wide binaries): STATUS ONLY
Status today: IN FORCE (row or information, no verdict weight)
Status sentence: Cite CQB1 beside the headline: CQ2's screening margin holds under the adopted Pi^6 blend (min Sigma/b 6.38e4 canonical / 4.90e4 alt), CQ2's numbers unchanged; a pre-data check, nothing to compute on DR4. (TASKS.md row W6; inventory_wide_binaries.json W6)

## 42. MW16 (T2, Milky Way): STATUS ONLY
Status today: DONE: GATE PASS (pre-data)
Status sentence: DONE: GATE PASS (pre-data; chi^2/N 0.72, worst 2.34 sigma, 37/37, slope -0.354 +- 0.162 vs Ou -0.343); not to be rerun; cite in the result. (closure_2026_11_25/SB1_self_built_dr4_curve/RESULT.md; GATE_SEAL.md; inventory_milky_way.json MW16)

## 43. MW6 (T3, Milky Way): STATUS ONLY
Status today: IN FORCE (scored)
Status sentence: Waits on a qualifying published DR4 halo-tracer analysis (none on release day); SB1 never feeds P5 and no self-built analysis may be added for P5 after 2026-12-02. When one appears: mwb1_score.py --score, stdout captured; state the external-field dipole beside any one-direction P5 label unless the owner rules otherwise (owner decision 12 open). (TASKS.md row MW6; inventory_milky_way.json MW6; decision 11-25 section 1; TASKS.md section 3 item 12)

## 44. MW7 (T3, Milky Way): STATUS ONLY
Status today: IN FORCE (scored)
Status sentence: Waits on a qualifying published DR4 halo-tracer analysis (none on release day); SB1 never feeds P5 and no self-built analysis may be added for P5 after 2026-12-02. When one appears: mwb1_score.py --score, stdout captured; state the external-field dipole beside any one-direction P5 label unless the owner rules otherwise (owner decision 12 open). (TASKS.md row MW7; inventory_milky_way.json MW7; decision 11-25 section 1; TASKS.md section 3 item 12)

## 45. MW8 (T3, Milky Way): STATUS ONLY
Status today: IN FORCE (scored)
Status sentence: Waits on a qualifying published DR4 halo-tracer analysis (none on release day); SB1 never feeds P5 and no self-built analysis may be added for P5 after 2026-12-02. When one appears: mwb1_score.py --score, stdout captured; state the external-field dipole beside any one-direction P5 label unless the owner rules otherwise (owner decision 12 open). (TASKS.md row MW8; inventory_milky_way.json MW8; decision 11-25 section 1; TASKS.md section 3 item 12)

## 46. MW9 (T3, Milky Way): STATUS ONLY
Status today: IN FORCE (scored)
Status sentence: Waits on a qualifying published DR4 halo-tracer analysis (none on release day); SB1 never feeds P5 and no self-built analysis may be added for P5 after 2026-12-02. When one appears: mwb1_score.py --score, stdout captured; state the external-field dipole beside any one-direction P5 label unless the owner rules otherwise (owner decision 12 open). (TASKS.md row MW9; inventory_milky_way.json MW9; decision 11-25 section 1; TASKS.md section 3 item 12)

## 47. MW10 (T3, Milky Way): STATUS ONLY
Status today: IN FORCE (scored)
Status sentence: Waits on a qualifying published DR4 halo-tracer analysis (none on release day); SB1 never feeds P5 and no self-built analysis may be added for P5 after 2026-12-02. When one appears: mwb1_score.py --score, stdout captured; state the external-field dipole beside any one-direction P5 label unless the owner rules otherwise (owner decision 12 open). (TASKS.md row MW10; inventory_milky_way.json MW10; decision 11-25 section 1; TASKS.md section 3 item 12)

## 48. MW11 (T3, Milky Way): STATUS ONLY
Status today: IN FORCE (scored)
Status sentence: Waits on a qualifying published DR4 analysis (vertical Jeans / K_z or local density; none on release day, DR4LIT1 3(b)); no self-built vertical analysis allowed. (TASKS.md row MW11; inventory_milky_way.json MW11)

## 49. MW12 (T3, Milky Way): STATUS ONLY
Status today: IN FORCE (scored)
Status sentence: Waits on a qualifying published DR4 K_z(R, z) map; no code path in mwb1_score.py; then by-hand scoring per CFG553 section 4, said so. (TASKS.md row MW12)

## 50. MW13 (T3, Milky Way): STATUS ONLY
Status today: IN FORCE (scored)
Status sentence: Waits on a qualifying published DR4 analysis (vertical Jeans / K_z or local density; none on release day, DR4LIT1 3(b)); no self-built vertical analysis allowed. (TASKS.md row MW13; inventory_milky_way.json MW13)

## 51. MW14 (T3, Milky Way): STATUS ONLY
Status today: IN FORCE (scored)
Status sentence: Waits on a qualifying published DR4 analysis with a tracer whose h matches; scalar through mwb1_score.py, vector by hand. (TASKS.md row MW14)

## 52. MW26 (T3, Milky Way): STATUS ONLY
Status today: IN FORCE (armed kill); not a Gaia DR4 release product: no instrument exists (decision 11-12b: 'None exists';…
Status sentence: Not a Gaia DR4 release product: no instrument exists; watch for a 100-200 kpc enclosed-mass profile with radius-to-radius covariance. (TASKS.md row MW26; decision 11-12b)

## 53. M1 (T3, Milky Way): STATUS ONLY
Status today: SCORED AS HISTORY ONLY WHEN A PUBLISHED ANALYSIS EXISTS (OWNER_DECISION_2026-11-15b Q9 names matrix rows 2, 3…
Status sentence: Scored as history only when a published analysis exists (OWNER_DECISION_2026-11-15b Q9); when one appears: score by hand as frozen, as history, label the theory (later lane). (TASKS.md row M1; inventory_milky_way.json map_rows_updated M1)

## 54. M2 (T3, Milky Way): STATUS ONLY
Status today: SCORED AS HISTORY ONLY WHEN A PUBLISHED ANALYSIS EXISTS (11-15b Q9)
Status sentence: Scored as history only when a published analysis exists (OWNER_DECISION_2026-11-15b Q9); when one appears: score by hand as frozen, as history, label the theory (later lane). (TASKS.md row M2; inventory_milky_way.json map_rows_updated M2)

## 55. M3 (T3, Milky Way): STATUS ONLY
Status today: SCORED AS HISTORY ONLY WHEN A PUBLISHED ANALYSIS EXISTS (11-15b Q9)
Status sentence: Scored as history only when a published analysis exists (OWNER_DECISION_2026-11-15b Q9); when one appears: score by hand as frozen, as history, label the theory (later lane). (TASKS.md row M3; inventory_milky_way.json map_rows_updated M3)

## 56. M4 (T3, Milky Way): STATUS ONLY
Status today: SCORED AS HISTORY ONLY WHEN A PUBLISHED ANALYSIS EXISTS (11-15b Q9)
Status sentence: Scored as history only when a published analysis exists (OWNER_DECISION_2026-11-15b Q9); when one appears: score by hand as frozen, as history, label the theory (later lane). (TASKS.md row M4; inventory_milky_way.json map_rows_updated M4)

## 57. M5 (T3, Milky Way): STATUS ONLY
Status today: SCORED AS HISTORY ONLY WHEN A PUBLISHED ANALYSIS EXISTS (11-15b Q9)
Status sentence: Scored as history only when a published analysis exists (OWNER_DECISION_2026-11-15b Q9); when one appears: score by hand as frozen, as history, label the theory (later lane). (TASKS.md row M5; inventory_milky_way.json map_rows_updated M5)

## 58. M6 (T3, Milky Way): STATUS ONLY
Status today: form-B rows: IN FORCE (scored) by 11-24b. Remaining readings: SCORED AS HISTORY ONLY WHEN A PUBLISHED ANALYSI…
Status sentence: Form-B rows IN FORCE (scored) by 11-24b, as MW1-MW14; remaining readings scored as history only when a published analysis exists. (TASKS.md row M6)

## 59. M7 (T3, Milky Way): STATUS ONLY
Status today: SCORED AS HISTORY ONLY WHEN A PUBLISHED ANALYSIS EXISTS (11-15b Q9 names S3; 11-24b section 6)
Status sentence: Scored as history only when a published analysis exists (OWNER_DECISION_2026-11-15b Q9); when one appears: score by hand as frozen, as history, label the theory (later lane). (TASKS.md row M7; inventory_milky_way.json map_rows_updated M7)

## 60. M8 (T3, Milky Way): STATUS ONLY
Status today: SCORED AS HISTORY ONLY WHEN A PUBLISHED ANALYSIS EXISTS (11-15b Q9 names GD1); RETIRED THEORY
Status sentence: Retired theory; scored as history only when a published analysis exists, stating no frozen rule exists. (TASKS.md row M8)

## 61. P0 (T4, wide binaries): FILLED
Status today: SUPERSEDED
Note: status SUPERSEDED, but TASKS.md asks for its [7(e)] lines as information

| footing | field | label/value | state | source |
|---|---|---|---|---|
| canonical | catalog fit line (canonical) | `  catalog [a0 canonical]             gamma_inf = 1.1375 +- 0.0475  (chi2/bin=1.16, bins=6, kappa=0.9932)` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/pipeline_dr4_fitlines.out` |
| canonical | [7(e)] raw line (canonical) | `    [7(e)] raw gamma_hat = 1.1375, sigma_fit = 0.0475; distance to Newton 1.000 = +2.89 sigma_fit` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/pipeline_dr4_fitlines.out` |
| canonical | [7(e)] superseded-record lines (canonical) | `    [7(e)] superseded record only: Amdt 11 Arm B ceilings 1.0450 / 1.0300 (VACUOUS per Amdt 12(c), not falsified)`<br>`    [7(e)] superseded record only: MI 1.1582 = -0.44 sigma_fit; MI ranges radial (1.1311, 1.1964), magnitude (1.1339, 1.2007).  No verdict word is emitted by design.` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/pipeline_dr4_fitlines.out` |
| canonical | [7(e)] declared-risk line (canonical) | `    [7(e)] no declared risk tripped (kappa = 0.9932 inside (0.95, 1.05); gamma_hat below the 1.23 edge)` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/pipeline_dr4_fitlines.out` |
| alt | catalog fit line (alt) | `  catalog [a0 alt footing]           gamma_inf = 1.1575 +- 0.0487  (chi2/bin=0.39, bins=7, kappa=0.9872)` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/pipeline_dr4_fitlines.out` |
| alt | [7(e)] raw line (alt) | `    [7(e)] raw gamma_hat = 1.1575, sigma_fit = 0.0487; distance to Newton 1.000 = +3.23 sigma_fit` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/pipeline_dr4_fitlines.out` |
| alt | [7(e)] superseded-record lines (alt) | `    [7(e)] superseded record only: Amdt 11 Arm B ceilings 1.0450 / 1.0300 (VACUOUS per Amdt 12(c), not falsified)`<br>`    [7(e)] superseded record only: MI 1.1582 = -0.01 sigma_fit; MI ranges radial (1.1311, 1.1964), magnitude (1.1339, 1.2007).  No verdict word is emitted by design.` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/pipeline_dr4_fitlines.out` |
| alt | [7(e)] declared-risk line (alt) | `    [7(e)] no declared risk tripped (kappa = 0.9872 inside (0.95, 1.05); gamma_hat below the 1.23 edge)` | FILLED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/pipeline_dr4_fitlines.out` |

Required beside it:
- SUPERSEDED; copied into the result as information; no verdict word. (TASKS.md row P0; condensed, read the cited lines)
- No verdict word is emitted by design. (wide_binary_pipeline.py printed [7(e)] line; condensed, read the cited lines)

## 62. P1 (T4, wide binaries): STATUS ONLY
Status today: WITHDRAWN
Status sentence: WITHDRAWN; none on the day; if the scorecard still lists it as live, correct the text after the release (text only). (TASKS.md row P1)

## 63. P2 (T4, wide binaries): STATUS ONLY
Status today: SUPERSEDED
Status sentence: SUPERSEDED; none. (TASKS.md row P2)

## 64. P10 (T4, wide binaries): STATUS ONLY
Status today: VOID
Status sentence: VOID; none. (TASKS.md row P10)

## 65. S9 (T4, wide binaries): STATUS ONLY
Status today: STALE-UNRESOLVED
Status sentence: STALE-UNRESOLVED: matrix row 13; mentioned beside row 1 (S8) until the owner says whether it rides with row 1 under Q7 or is retired (owner decision 13). (TASKS.md row S9; section 3 item 13)

## 66. S12 (T4, wide binaries): STATUS ONLY
Status today: NOT A REGISTRATION
Status sentence: NOT A REGISTRATION; none. (TASKS.md row S12)

## 67. W11 (T4, wide binaries): STATUS ONLY
Status today: NOT A REGISTRATION
Status sentence: NOT A REGISTRATION; none. (TASKS.md row W11)

## 68. W12 (T4, wide binaries): STATUS ONLY
Status today: SUPERSEDED
Status sentence: SUPERSEDED; none. (TASKS.md row W12)

## 69. W13 (T4, wide binaries): STATUS ONLY
Status today: STALE-UNRESOLVED
Status sentence: STALE-UNRESOLVED: placed (information or retired) only by a dated line from the lead or owner (owner decision 13). (TASKS.md row W13; section 3 item 13)

## 70. W14 (T4, wide binaries): STATUS ONLY
Status today: WITHDRAWN
Status sentence: WITHDRAWN; the README badge fix is text only, when the owner allows. (TASKS.md row W14; section 3 item 14)

## 71. W15 (T4, wide binaries): STATUS ONLY
Status today: NOT A REGISTRATION
Status sentence: NOT A REGISTRATION; if compared to DR4, label post hoc. (TASKS.md row W15)

## 72. M9 (T4, Milky Way): STATUS ONLY
Status today: STALE-UNRESOLVED: 11-15b Q9 names CFG553, S3, GD1 and matrix rows 2, 3, 26, 29, 31, not G026; the map says 'a…
Status sentence: STALE-UNRESOLVED: 11-15b Q9 does not name G026; the owner may confirm it falls under Q9 with M2 (text only), else it stays unresolved (owner decision 13). (TASKS.md row M9; section 3 item 13)

## 73. MW25 (T4, Milky Way): STATUS ONLY
Status today: NOT SCORED BY DECISION
Status sentence: NOT SCORED BY DECISION; list any DR4 cluster / tail result as unlabelled. (TASKS.md row MW25)

## 74. MW27 (T4, Milky Way): STATUS ONLY
Status today: RETIRED THEORY (by the scorecard as quoted in DR4MAP section 6); not named in Q9 of 11-15b
Status sentence: RETIRED THEORY; none; listed so the ranked list knows it exists. (TASKS.md row MW27)

## 75. MW28 (T4, Milky Way): STATUS ONLY
Status today: NOT REGISTERED (untracked review; no seal, no decision)
Status sentence: NOT REGISTERED; cannot be registered after 2026-12-02 as a pre-data prediction. (TASKS.md row MW28)

