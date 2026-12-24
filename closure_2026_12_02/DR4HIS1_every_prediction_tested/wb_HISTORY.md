# DR4HIS1, wide-binary rows: every Gaia DR4 wide-binary prediction of the record, classified and ready to score as history

**Checked again on 2026-12-23 ([WBM1](../../closure_2026_12_23/WBM1_full_map_of_wide_pairs/CORRECTIONS.md)):** rows P4 (killed), P7 (direction split) and S5 (window excluded) do not stand.

Written 2026-12-02 under `FROZEN_CRITERIA.md` (this folder) and owner decision 2026-12-02g. Nothing here has been run on
Gaia DR4: the registered DR4 wide-binary catalogue did not exist when this was written. Everything below that carries a
number was run on the Gaia DR3 catalogue as a code-path rehearsal (NON-SCORING, evidence for nothing).
kappa = 1/2 FITTED; canonical and alt footings never pooled; not theory closed. Nothing here says the data favour the
framework. A retired prediction the data fit is not a point for the adopted theory; one that fails is not a mark against it.

## The command for DR4 (run from the repository root, once the primary catalogue and the pipeline's fit lines exist)

```
nice -n 15 python3 -B closure_2026_12_02/DR4HIS1_every_prediction_tested/wb_score.py \
  --release-dir dr4_push_2026_11_05/DP3_release_day/release_2026_12_02 \
  --catalog dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/wide_binaries_dr4.csv
```

It refuses to run if `wide_binaries_dr4.csv` or `pipeline_dr4_fitlines.out` is missing, or if the fit lines do not carry
exactly one primary fit per footing. It reads, read-only, from the release folder: `pipeline_dr4_fitlines.out` (required),
`sigma_sys_dr4.json` and `sigma_sys_dr4_ruwe_info.json` (ladder rungs for the stability requirements), `sepbins_dr4.json`
(O16; if absent it computes the same statistic with DP8's registered code), `outcome_map_dr4.json` (O15 labels, read only,
for the branch naming), `nss_off_rung_dr4.csv` and `G10_seed_label.out`; and the once-only R result
`campaign_fresh_gravity/CFG816_dr4_r_statistic_scoring/cfg816_r_dr4_results.json` if it exists (read only). It writes
`wb_score_dr4.out`, `wb_rows_dr4.json` and `wb_sepbins_nssoff_dr4.json` into this folder. It never calls a fit of the frozen
pipeline, never touches the R run, and has no network. About one minute, under 1 GB.

Files: `wb_score.py` (scorer), `wb_h2.py` (independent second evaluation, H2), `wb_rows_meta.py` (the 38 rows),
`wb_rows.json` (the 38 rows: class, deciding sentences, prediction, rule, what C / D rows would need),
`wb_rehearsal_dr3.out` and `wb_rows_dr3_rehearsal.json` (DR3 rehearsal), `wb_sepbins_nssoff_dr3.json`, `wb_twin.out`.

## Counts

A 17 (9 scored here: P0, P3, P4, P5, P6, P7, P8, S5, W4; 8 scored by the registered chain and only read here: S1, S2, S3,
W1, W2, W8, P9, S6), B 6 (P1, P2, S4, S7, S8, W5), C 4 (S11, W7, W11, W14), D 11 (P10, S9, S10, S12, W3, W6, W9, W10, W12,
W13, W15). Total 38.

## The 38 rows

| id | class | scored by | status | prediction | rule | deciding sentence (file:line) |
|---|---|---|---|---|---|---|
| P0 | A | this lane | SUPERSEDED (targets); z-rule and error model still bind | 2026-07-16 targets: framework-MI 1.09 (band 1.05-1.10), framework-as-MG 1.137, MOND benchmark 1.33, Newton 1.00 | section 1.5: z_H = (g - H)/sigma_tot, sigma_tot = sqrt(sigma_fit^2 + 0.02^2); 'Consistent with H' /z/<2; 'H disfavored' /z/>3; 'supports H over H'' both; guard zone g > 1.20 = no hypothesis verdict; any non-Newtonian verdict needs the stability requirements (ladder shifts < 1 sigma_fit, kappa in [0.95, 1.05], NSS-off probe toward the verdict) else 'systematic-limited, no verdict'; canonical footing decides, alt reported | `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md:626` "requires /z_H/ < 2"; `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md:649` "Stability requirements for any non-Newtonian verdict" |
| P1 | B | this lane | WITHDRAWN (Amendment 6) | Amendment 1 gated branch: gamma_v 1.0004-1.0006 at 2-30 kAU; p = 3 excess beyond ~50 kAU; five falsifiers | falsifiers (i)-(iv) need pairs beyond 30-50 kAU (class C part); falsifier (v) 'gamma_v ~ 1.09 detected inside 30 kAU' states no threshold for 'detected' or '~': compared, no label | `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md:105` "(v) γ_v ≈ 1.09 detected *inside* 30 kAU"; `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md:475` "AMENDMENT 1's BASIS IS WITHDRAWN" |
| P2 | B | this lane | SUPERSEDED (A8, A9, A10) | ungated alpha=2 1.0310 (range 1.0218-1.0472, A4(d)/A7(b)); Route A MI 1.1582 (1.1311-1.1964 radial / 1.1339-1.2007 magnitude, A8(b)); MG provisional 1.2139 / 1.2592 (A9(b)) | A7(e), A8(k), A9(f): report raw gamma-hat with sigma_fit and the distances, never a single verdict word | `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md:457` "never a single verdict word"; `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md:792` "Amendment 7(e)'s requirement already forbids"; `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md:891` "never a single verdict word — REAFFIRMED" |
| P3 | A | this lane | IN FORCE (row or information, no verdict weight) | Arm A (A10): 1.1614-1.1814 canonical / 1.1917-1.2267 alt; no-verdict edge 1.23 | A11(d): 'Falsified' = > 3 sigma_tot on the wrong side of the arm's edge (floor 1.1614 / 1.1917), sigma_tot = sqrt(sigma_fit^2 + 0.02^2); g > 1.23 no verdict; A10(e): in-band with kappa outside [0.95, 1.05] = 'systematic-limited, no verdict' | `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md:1139` "Falsified" = > 3σ_tot on the wrong side of the arm's edge" |
| P4 | A | this lane | IN FORCE (row or information, no verdict weight) | Arm B corrected (A12): 1.0000 +- 0.0025 both footings (1.0025 +- 0.0037 sunward gate only) | A12(d): killed from above at gamma-hat >= 1.084 (both footings); otherwise not killed, 'indistinguishable from Newton by this estimator' (A12(g)), never confirmed | `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md:1244` "≥ 1.129 → ≥ 1.084"; `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md:1268` "Arm B is not a testable arm of this preregistration" |
| P5 | A | this lane | IN FORCE as information (11-15); DR4OC1 v1.1 section 4 lists 'Embedded systems Newtonian' as retired | Arm C (A13): gamma_v = 1.000 exactly, pooled, both footings | A13(d): z_C = (g - 1)/sigma_tot; consistent /z/<2; disfavored /z/>3 (z <= -3 sub-Newtonian); z >= 3 falsified IF the stability requirements pass, else 'systematic-limited, no verdict'; g > 1.23 no verdict; survival never confirmation | `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md:1324` "The frozen verdict rule is unchanged: "consistent" means"; `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md:1327` "The z-rule is operative." |
| P6 | A | this lane | IN FORCE (row or information, no verdict weight) | A14(b) derivation chain: 1.000 <= gamma_v <= 1.0725 canonical / 1.0900 alt | A14(d): <= ceiling consistent; ceiling to 1.157 (1.174 alt) not a kill; >= 1.157 (1.174) falsified at every allowed xi IF the stability requirements pass, else 'systematic-limited, no verdict'; > 1.23 no verdict | `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md:1473` "falsified at every allowed ξ" |
| P7 | A | this lane | IN FORCE (row or information, no verdict weight) | sample-level anisotropy perpendicular-dominant, +0.0013 to +0.0046 in boost units (A10(d2)); an Arm-A rule (A11(b)) | A2(f)/A11(d2): an opposite-sense split at >= 3 sigma falsifies the derived EFE; A20: quoted only if MEASURABLE (neither projected fit on the grid edge 0.90 or 1.50), else NOT QUOTED | `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md:994` "A measured anisotropy of the opposite sense at ≥3σ falsifies the"; `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md:1763` "the anisotropy split is **MEASURABLE** only if" |
| P8 | A | this lane | IN FORCE as information (11-15) | A21 settling working model: gamma = 1.000 | A21(c): Arm C's rows unchanged; 1.084-1.23 with stability passing falsifies the settling model with Arm C; survival never confirmation | `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md:1789` "Arm C's decision rows score it unchanged" |
| P9 | A | registered chain (read only) | IN FORCE; R rule beside the headline | CFG800 R statistic, scored for CFG740's stiffness construction only | A22: KILLED iff R - 1 >= 0.01 and >= 3 sigma_R; CONSISTENT unreachable; CFG816 contamination-limited rule; run once at G14 | `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md:1809` "requires both R − 1 ≥ 0.01 and R − 1 ≥ 3σ_R" |
| P10 | D | not scored | VOID (A5) | section 2 s^TX boost dipole (Earth-Saturn ranging template) | section 2.3 bands, voided | `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md:399` "VOID under α = 2" |
| S1 | A | registered chain (read only) | IN FORCE (headline for the adopted theory) | CQ2: v3s wide binaries screened and Newtonian (gamma_r - 1 = 4.45e-5 / 4.01e-5 at 30 kAU); through the pipeline = Newton | no rule of its own; scored by S2's D2 rows (and the R rule beside it) at O15 | `cq_lanes_2026_11_04/CQ2_v3s_dr4_seal/SEALED_PREDICTION.md:5` "this seal adds no rule"; `prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-15_DR4_FORM_B_READING.md:4` "The 11-05 rows" |
| S2 | A | registered chain (read only) | IN FORCE (headline for the adopted theory) | D2 fork rows: screened excluded iff g - 1 >= 3 sigma; law-first excluded iff anchor - g >= 3 sigma; sigma with sigma_sys(b) | dr4_outcome_map.py frozen order (guard, sub-Newton, gate, rows, robustness) | `prep_2026/gaia_dr4_prep/NOTE_2026-10-22_FORK_SCORING_PRE_DR4.md:30` "law-first excluded" |
| S3 | A | registered chain (read only) | IN FORCE (illustrative arithmetic on S2) | 11-05 outcome-map bands (edges move with N and sigma_sys) | S2's 3-sigma rule is operative; the bands are its arithmetic | `prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-05_DR4_FORKS.md:8` "Every band below is arithmetic on rules already frozen" |
| S4 | B | this lane | IN FORCE (information, 11-05 D2 (a)) | CW1 through the pipeline: N 1.002 / 1.010, PQ (bare law) 1.149 +- 0.027 / 1.208 +- 0.007, LOC3 0.986 / 0.981, LOC1 0.989 / 0.979, E55 1.214 / 1.276, HALF 1.219 / 1.266 (canonical / alt); Q_pred per form (DR3 geometry) | no data rule: section 4's labels are pre-data separations; section 5 'rules out' with no threshold; Q's z is defined against DR3's Q_obs only. Compared: (g - gamma_inf)/sigma_fit and (Q_obs - Q_pred)/sigma_Q, sigma_Q = sqrt(sigma_stat^2 + 0.020^2) | `cw_lanes_2026_11_04/CW1_wide_binary_seal_dr4/SEALED_PREDICTION.md:146` "A Newtonian result (γ_inf about 1.00) rules out"; `cw_lanes_2026_11_04/CW1_wide_binary_seal_dr4/SEALED_PREDICTION.md:99` "DR4 runs the same estimator on its own pairs." |
| S5 | A | this lane | IN FORCE (description, not adopted) | FN6 window points (gamma_inf per (p, L_MW)); Newton through the same pipeline 0.9919 / 0.9794 | sigma_tot = sqrt(0.0276^2 + spread^2); EXCLUDED if /g - gamma_inf/ > 3 sigma_tot; CONSISTENT if <= 2; TENSION otherwise; the window is EXCLUDED on a footing only if every point is | `finish_2026_11_04/FN6_powerlaw_screening/SEALED_PREDICTION_DR4.md:8` "EXCLUDED if abs(gamma_hat - gamma_inf) > 3 sigma_tot" |
| S6 | A | registered chain (read only) | IN FORCE (row; scored only through R) | CFG740 envelope gamma_v - 1 <= 1/2 (s/5.754 pc)^2 (8.9e-4 at 50 kAU); falsifiers gamma_v >= 1.01 at s <= 50 kAU; log-slope 2 | scored only through R (A22(c)4); D7 N7: falsifier 1 beyond ~37 kAU and falsifier 2 not scored; the envelope line has no error model | `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md:1811` "in CFG800 means"; `campaign_fresh_gravity/CFG740_sealed_wb_slope2/FROZEN_CRITERIA.md:33` "γ_v ≥ 1.01 at s ≤ 50 kAU kills the construction" |
| S7 | B | this lane | IN FORCE (information row, 11-15b Q7) | G018 binned gamma_v(s): table 1.0020 (1-3), 1.0134 (3-6), 1.0287 (6-10), 1.0386 (10-15), 1.0440 (15-22), 1.0467 (22-30 kAU); its reading: ~1.06 at 1-3 rising to ~1.10-1.11 at 20-30 kAU (registered bracket 1.095-1.111 at 20 kAU) | no numeric rule ('DR4's binned profile decides between Newton (kill the field half), the identification (confirm)'); the observed estimator is not defined; the period-separation half needs orbital periods | `glm53_push/G018_dr4_binned_prediction.out:71` "DR4's binned profile decides between Newton (kill the"; `prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-15b_DR4_OPEN_GAPS.md:40` "are not scored for the adopted theory" |
| S8 | B | this lane | IN FORCE (information row, 11-15b Q7) | Falsifier matrix row 1, the DR4 ridge: gamma_v plateau in [1.047, 1.11] at 10-30 kAU; P-s excess +18.4 % at 30.7 sigma; break at 7.4 kAU | kill = Newtonian ridge level AND Newtonian P-s ridge; the P-s half needs per-pair orbital periods P_yr (dr4_scorer.py input), so the kill cannot be evaluated; the level half is compared | `deepseek_push/FALSIFIER_MATRIX.md:14` "Newtonian ridge level AND a Newtonian P–s ridge"; `deepseek_push/dr4_scorer.py:11` "rows of (P_yr, s_kAU, gamma_v)" |
| S9 | D | not scored | STALE-UNRESOLVED | Matrix row 13 K1: the DR4 ridge at the RAR scale kills a0_DE-alone | rests on row 1's P-s ridge | `deepseek_push/FALSIFIER_MATRIX.md:26` "K1 = **the DR4 ridge at the RAR scale**" |
| S10 | D | not scored | NOT A REGISTRATION (its own record); 11-15b Q7 lists E6/E7 for one information sentence | deepseek E6: gamma_v rising 1.002 -> 1.047 to 30 kAU; E7: 7.4 kAU P-s break | none of its own | `closure_2026_11_12/DR4MAP_gaia_dr4_registry_map/DR4_MAP.md:61` "must not be represented as registered"; `deepseek_push/PREDICTIONS.md:15` "1.002 → 1.047" |
| S11 | C | not scored | IN FORCE as information (CZ1 defect noted by CW1) | KT20 filter: gamma = g/g_N suppressed below 5-8 kAU, plain QUMOND above ~15 kAU (1D, spherical average) | 'PREDICTION, nothing graded' | `rebuild_2026_10_22/KT20_filter_wide_binaries/README.md:25` "the projection onto observed velocities isn't done"; `rebuild_2026_10_22/KT20_filter_wide_binaries/README.md:1` "PREDICTION, nothing graded" |
| S12 | D | not scored | NOT A REGISTRATION (owner quarantine) | gemini38: 1.116-1.135 at 20 kAU | none | `closure_2026_11_12/DR4MAP_gaia_dr4_registry_map/DR4_MAP.md:63` "owner quarantine of that exercise" |
| W1 | A | registered chain (read only) | IN FORCE (headline scoring rule) | not a prediction: sigma_sys(b) with the seed-mean NSS-off entry | gate 0.048 / 0.058; chain steps G11, G11S, O12 | `prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-05c_DR4_SEED_MEAN_NSS_OFF.md:1` "the NSS-off entry of σ_sys(b) as a seed mean" |
| W2 | A | registered chain (read only) | IN FORCE (headline label rule) | not a prediction: UNDECIDED if the seed-mean entry or the NSS-off rung is unavailable | 11-24 / 12-01 | `prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-24_DR4_SEED_MEAN_FALLBACK.md:32` "UNDECIDED here means the registered error could not be measured" |
| W3 | D | not scored | IN FORCE (reporting rule, only if the chain stops) | not a prediction: the stopped-chain rule (11-28 D3) | a branch named only if every allowed label gives the same branch | `prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-28_DR4_LAST_PREDATA_ITEMS.md:86` "A branch is named only if every such label gives the same branch." |
| W4 | A | this lane | IN FORCE (row or information; a branch name is never a verdict) | DR4BR1 branches per footing: BN Newton 1.000; BS chain up to 1.0725 / 1.0900; BL bare law 1.1875-1.1950 / 1.2375-1.2425; BM the gap; dead if its own template is rejected | DR4BR1 profile rule (A3): templates with one free offset /c/ <= 0.05; order BS, BN, BL with Delta chi2 >= 9; rejected at p < 0.0027; compatible with the frozen label else split; BS/BL need the NSS-off rung's 20-30 kAU bin within 1 sigma | `closure_2026_11_25/DR4OC1_outcome_complete_paper/DR4OC1_outcome_complete_registration_2026.tex:87` "The chain is named if it beats both others by"; `closure_2026_11_25/DR4BR1_outcome_branch_registry/README.md:5` "a branch name is never a" |
| W5 | B | this lane | IN FORCE (report-only, 11-15b Q8) | A14(c) r_b per s_proj bin [2,3,5,7,10,15,20,30] kAU; xi-hat by chi2 against the chain's templates; forecast sigma(ln xi) 0.20 / 0.15-0.16 at xi <= 0.04 pc, N 30,000 | a measurement conditional on the chain's law, not a verdict statistic; r_b flat at zero is Newton's and Arm C's signature | `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md:1449` "measurement conditional on the chain's law, **not** a verdict statistic" |
| W6 | D | not scored | IN FORCE (pre-data, labelled MARGIN HOLDS, UNCHANGED) | CQB1: CQ2's screening margin under the Pi^6 blend | pre-data label | `closure_2026_11_15/CQB1_cq2_under_blend/RESULT.md:3` "MARGIN HOLDS, UNCHANGED" |
| W7 | C | not scored | IN FORCE (information vetoes; GO lines absent) | VET1 information-only contamination vetoes on the primary catalogue | VET1 section 5 words; no verdict weight | `closure_2026_12_01/VET1_dr4_information_vetoes/RESULT.md:12` "V1 has no reading (NEEDS OWNER)"; `closure_2026_12_01/VET1_dr4_information_vetoes/FROZEN_CRITERIA.md:13` "VET1 has no verdict weight for any theory" |
| W8 | A | registered chain (read only) | IN FORCE (reporting label on every gamma-hat row) | not a theory prediction: A18 'seed-sensitive' label | chain step G10 (seed_label.py --evaluate) | `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md:1708` "with the label **"seed-sensitive"**" |
| W9 | D | not scored | IN FORCE (sample definition) | not a prediction: cut-12 placement (A17, 12-02, 12-02b) | sample definition | `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md:1620` "THIS AMENDMENT FIXES HOW CUT 12" |
| W10 | D | not scored | IN FORCE (reported sample variants) | not a prediction: A15(c), A16(a)/(b), CFG825 variant catalogue | reported beside the primary, never substituted | `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md:563` "never substituted"; `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md:1529` "MAPS THE FROZEN CUT LIST" |
| W11 | C | not scored | NOT A REGISTRATION (listed in DR4OC1 v1.1 section 4) | wide-binary orbit shape: mean cos^2 gamma raised by 0.012-0.019 beyond 2 kAU | none; its lane: NOT SEPARABLE in practice | `closure_2026_11_28/DR4LP1_last_predata_items/DR4OC1_v1_1_addendum_2026.tex:181` "Wide-binary orbit shape."; `closure_2026_11_28/DR4LP1_last_predata_items/DR4OC1_v1_1_addendum_2026.tex:155` "None of these is form B's, and none is scored for form B." |
| W12 | D | not scored | SUPERSEDED (August, retired) | Oort-cloud comets and wide binaries moving together (conditional joint EFE signature) | conditional; nothing frozen | `closure_2026_11_28/DR4LP1_last_predata_items/DR4OC1_v1_1_addendum_2026.tex:174` "Oort-cloud comets and wide binaries moving together."; `opus_48_extended_research/papers/OORT_CLOUD_EFE_INSTRUMENT.md:120` "No detection is claimed and nothing is frozen." |
| W13 | D | not scored | STALE-UNRESOLVED | Arm A target under a local a0: a conditional 'charge meter' | none (a note about the registration) | `opus_48_extended_research/papers/DR4_TARGET_UNDER_LOCAL_A0.md:14` "the registration itself is untouched" |
| W14 | C | not scored | WITHDRAWN (v6) | July cubic separation law: gamma_v - 1 ~ s^3 beyond ~50 kAU (p = 3); five falsifiers | its own; branch withdrawn | `opus_48_extended_research/papers/WB_CUBIC_GATE_LAW.md:58` "this law is already falsified without any new observation."; `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md:110` "this test cannot be run on DR3" |
| W15 | D | not scored | NOT A REGISTRATION (their own text) | NLX1 / L3K1 candidate-action wide-binary boosts | none | `closure_2026_11_30/NLX1_nonlocal_metric_candidate/RESULT.md:185` "this is not a registered prediction"; `closure_2026_12_01/L3K1_l3_norm_khronon/RESULT.md:168` "Reported, not graded" |

## Class C and D rows: what each would need

| id | class | what it would need |
|---|---|---|
| P10 | D | Not a Gaia DR4 quantity (a planetary-ephemeris range residual), and its bands are void by Amendment 5. |
| S9 | D | Rests on the period-separation ridge, which needs per-pair orbital periods: not a Gaia DR4 quantity. |
| S10 | D | Not a registration by its own record (G026). E7 also needs orbital periods. Q7's information sentence is printed. |
| S11 | C | Its gamma is a 3D force ratio; turning it into the observed velocity statistic needs the projection and population method the seal does not fix (CW1 did a successor version, carried as S4's forms). ESA's DR4 holds the raw data; the work is a CW1-size solve per form, and no rule exists to grade it. |
| S12 | D | Not a registration by its own record: a quarantined exercise. |
| W3 | D | Not a prediction: a reporting rule for a stopped chain, run by hand by the lead only if the chain stops at G11S/O12. |
| W6 | D | Not a Gaia DR4 quantity: a pre-data theory check, labelled before the data. |
| W7 | C | A per-star DR4 fetch (RV jitter and spurious-signal columns) that needs GO VET1 (absent), GO VET1 DR3 for its K2 check (absent) and the owner's V1 reading. ESA's DR4 holds the columns; the work is VET1's own lane. |
| W9 | D | Not a prediction: a sample definition applied by the chain at G5. |
| W10 | D | Not a prediction: reported sample variants (no wrapper command; by hand or 'not run'). |
| W11 | C | The angle between each pair's relative velocity and its separation: the registered catalogue carries /v_perp/ and the separation's position angle, not the velocity direction. ESA's DR4 holds both stars' proper motions; a new catalogue column and the hunt lane's estimator (file not located) would be needed. Also not a registration by DR4OC1 v1.1. |
| W12 | D | Not a Gaia DR4 quantity (comet aphelia), and nothing was frozen by its own text. |
| W13 | D | Not a registration by its own record: a note about Amendment 10's target, conditional on an unmeasured local charge. |
| W14 | C | The shape test needs ~2000 clean pairs per bin beyond 50 kAU; the registered catalogue stops at 30 kAU (cut 6). ESA's DR4 holds the raw pairs; a separate wide-separation build and slope fit (method not fixed) would be needed. Its own v6 text records falsifier #5 as reached from the theory's side. |
| W15 | D | Not a registration by its own text; any comparison is post hoc. |

## Statements in the registration papers checked against the rows

Every DR4 wide-binary statement found in DR4OC1 v1.0 (`closure_2026_11_25/DR4OC1_outcome_complete_paper/`), its v1.1
addendum (section 3 D3; section 4's list) and its v1.2 addendum (no wide-binary statement) is one of the 38 rows: the branch
table and follow-on test (W4), the guard-zone naming (W4), the error rule if a computation cannot finish (W2), D3 (W3),
'Embedded systems Newtonian' (P5), the Oort-cloud joint signature (W12), the wide-binary orbit shape (W11). One registered
sentence has no rule of its own and is carried inside W4 without being scored: v1.0's 'Mass' paragraph (the bare law boosts
low-mass pairs more at 3-10 kAU; "It is registered, and DR4 alone will not see it"; per-bin z at most 0.61 at N 8,000). It
is class C by its own words (needs a mass-split statistic the paper does not fix and a sample DR4 does not reach).

## Where two files disagree (both readings kept)

- P5: the 11-15 decision prints Arm C as information, in force; DR4OC1 v1.1 section 4 lists 'Embedded systems Newtonian'
  (hierarchical ownership) as retired. Scored here either way as history.
- P3: Amendment 11(d)'s sentence ('Falsified' = more than 3 sigma_tot below the floor) and its table (falsified below 1.056,
  'disfavored 2.8-3.8 sigma_tot' for 1.056-1.084) overlap; the sentence is applied, the 1.056 edge (also printed by the frozen
  pipeline for both footings) is printed beside it with a flag when the two differ.
- P6: Amendment 14(d)'s edges 1.157 / 1.174 are fixed numbers drawn at sigma_tot 0.028; the ceiling plus 3 measured sigma_tot
  is printed beside them (on DR3, 1.248 / 1.255).
- P0: section 1.5 (sealed 07-16) carries label words; Amendment 7(e) later forbids a single verdict word for 1.0310. P0 is scored
  with section 1.5's words (the version that sealed it); P2 (A4 / A7 / A8 / A9 targets) is class B under 7(e), 8(k), 9(f).
  P0's guard edge is 1.20 as sealed (later 1.26 by A9, 1.23 by A10).
- S7: G018's own table (1.002 to 1.047) and its own reading paragraph (about 1.06 rising to 1.10-1.11, the registered bracket
  1.095-1.111 at 20 kAU) disagree; both are printed. G018 defines no observed estimator; the A14(c) ratio on G018's own bins
  is the session's choice, labelled so.
- S8: falsifier-matrix row 1 still quotes Arm B killed at >= 1.129; Amendment 12 had moved it to 1.084 a week earlier.
- S10: G026 says E6 / E7 must not be represented as registered; decision 11-15b Q7 lists them for one information sentence.
  Class D here, with Q7's sentence printed.
- The section 1.5 stability requirements: the ladder's 'RV-screened subsample only' rung is not built by the registered chain,
  so no 'falsified' word (P5, P6, P8, and P0's non-Newtonian words) can be completed; any failing rung gives 'systematic-limited,
  no verdict'. 'Toward the verdict value' for a boost-side verdict is read as 'turning the screen ON raises gamma-hat' (the
  session's reading). Ladder shifts are taken inside the O12 / O12r files against their own base fit, which on DR3 differs from
  the pipeline's primary fit on alt (1.0700 against 1.0775; a different model-population size).
- W4: the NSS-off rung's gamma-hat passed to DR4BR1's naming is the rung's own fit (O12's V3 entry), not the 11-05c seed-mean
  entry that enters sigma_sys(b).
- S4: CW1's Q predictions were computed on DR3's pair geometry; the seal does not say they are recomputed on DR4's pairs.

## DR3 rehearsal (NON-SCORING, code path only: evidence for nothing)

`wb_rehearsal_dr3.out`. Every class A and B scorer reached its line (H3 15 / 15); H1 PASS (38 rows, ids equal the inventory's,
every quoted sentence found on its cited line); H2 PASS (18 of 18 label codes reproduced by `wb_h2.py`); DP8's separation bins
recomputed here equal the registered `sepbins_dr3.json` row for row; CW1's Q reproduces the seal's DR3 values exactly
(+0.0011 +- 0.0280 / +0.0016 +- 0.0300). Twin (`wb_twin.out`, `WB_TWIN=1`): Arm B's kill inequality reversed; H2 FAILS on P4
on both footings, so the twin bites.
