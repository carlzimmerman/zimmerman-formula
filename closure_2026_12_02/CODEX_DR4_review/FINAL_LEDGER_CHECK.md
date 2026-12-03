# Gaia DR4 final ledger check

**December 2, 2026, 5:45 p.m. EST.** This audit covers the repository’s release-day products through the version 2.0 results deposit. The follow-ups below add the companion tests and a direct replay of the original July force curves. It supersedes the pending scores and directional comparison in the 3:20 p.m. review. The closest numerical call was a historical modified-gravity prediction of **1.137** for the deep-regime wide-binary velocity ratio. The canonical DR4 fit gave **1.1375 ± 0.0629** including systematics. The adopted screened Form B received **UNDECIDED** on both calibrations. [Earlier review](REVIEW.md) · [Final results deposit](https://doi.org/10.5281/zenodo.24763220)

## What was written before DR4

| Date and snapshot | Prediction and comparison |
|---|---|
| July 2, `214276ba5b` | The deposited calculation gives the modified-gravity velocity ratio 1.137 at 10 kAU and **1.1389** asymptotically. The prose gives 1.137–1.139 and calls a measurement in [1.10, 1.14] with at least 4% error ambiguous. The original script reproduced its stated numbers. [Dated forecast](https://github.com/carlzimmerman/zimmerman-formula/blob/214276ba5be719108053a6caf704b57eee81967d/real_research/PREREGISTERED_EMPIRICAL_FLEET_2026-07.md#L28) · [Calculation](../../real_research/reviews/wb_dr4_prereg_framework_curve.py) |
| July 16, `f617640aeb` | The formal registration names **1.137** for the framework-as-modified-gravity point-field prescription and **1.09** for its then-primary modified-inertia prescription. The canonical measurement is 0.0005 above the quoted gravity target and 0.0014 below its calculated asymptote. Each gap is smaller than one 0.0025 estimator step. The original rule returned “systematic-limited, no verdict” for both framework targets. The registration also calculated 1.134 for a different modified-inertia prescription with the conventional acceleration scale. [Frozen registration](https://github.com/carlzimmerman/zimmerman-formula/blob/f617640aeb2a22912126a0e979a898ba2606436f/prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md#L54) · [Historical scores](../DR4HIS1_every_prediction_tested/wb_score_dr4.out) |
| August 3, `6d364c54b4` | Amendment 8 gave **1.1582** for Route A modified inertia under the canonical primary external field. The canonical fit is 0.0207 lower. The alternate primary calculation gave **1.1964** and its fit is 0.0389 lower. The numerical gap of 0.0007 compares different acceleration calibrations. The amendment called for numerical distances only. Both calibrations use the same 7,416 pairs. [Dated amendment and hash](../../prep_2026/gaia_dr4_prep/AMENDMENT8_HASH.txt) |
| September 16, `14a237c04d` | The matrix specified a **1.047–1.11** plateau at 10–30 kAU. Its three measured bin centers fell inside the interval, as detailed below. Its joint test also needed individual orbital periods, which the registered pair catalogue did not supply. [Dated matrix](../../deepseek_push/FALSIFIER_MATRIX.md) · [Historical row S8](../DR4HIS1_every_prediction_tested/wb_score_dr4.out) |

The SHA-256 of the July 2 theory source, `real_research/reviews/wb_dr4_prereg_framework_curve.py`, is `6b8fad626067e076219f56309144b7d56c1050f129601b2d73f3286911ac3798`. It matches the hash in the July 16 manifest. The July observable is a **velocity ratio**. The June 14 note also contains the digits 1.137, there explicitly defined as a gravity ratio equivalent to a velocity ratio of 1.066. [July 2 source snapshot](https://github.com/carlzimmerman/zimmerman-formula/blob/214276ba5be719108053a6caf704b57eee81967d/real_research/reviews/wb_dr4_prereg_framework_curve.py#L13) · [June definition](../../opus_48_extended_research/reviews/PURE_MI_WIDEBINARY_GAMMA_ROUTE1_2026-06-14.md)

| Separation | Pairs | Measured bin velocity ratio, 1 + r_b |
|---|---:|---:|
| 10–15 kAU | 619 | 1.0726 ± 0.0401 |
| 15–20 kAU | 262 | 1.0494 ± 0.0643 |
| 20–30 kAU | 136 | 1.1035 ± 0.0839 |

These bins summarize disjoint subsets of the same catalogue that supplied the fitted asymptote. In the later seven-bin shape check, the pipeline templates at 1.137 and 1.09 both fit. Their respective χ² values were 4.5 and 2.6 on the canonical calibration, 4.2 and 2.8 on the alternate. Newton with a fitted 4.4% common velocity-scale offset gave 5.1. The shape check used statistical errors and carried no registered decision weight. [Registered bins](../../dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/sepbins_dr4.json) · [Seven-bin analysis](../../closure_2026_12_03/ARA5_dr4_shape_test/RESULT.md)

## Final wide-binary scores

| Calibration | Fitted ratio | Statistical error | Registered systematic error | Total error | Distance above Newton | Registered decision |
|---|---:|---:|---:|---:|---:|---|
| Canonical | 1.1375 | 0.0475 | 0.04125 | 0.0629 | 2.19σ | UNDECIDED |
| Alternate | 1.1575 | 0.0487 | 0.03000 | 0.0572 | 2.75σ | UNDECIDED |

Screened Form B predicts an effectively Newtonian ratio. Both systematic-error gates passed. Its registered 3σ exclusion thresholds were 1.1887 and 1.1716, respectively. Distances below the alternative bare-law anchors were 0.38σ and 0.60σ. The alternate calibration’s diagnostic error prescription (e) returned SCREENED_EXCLUDED. The registered prescription was (b). The separate stiffness statistic was **R = 1.1033 ± 0.1590** from 435 pairs, also **UNDECIDED**. [Complete outcome map](../../dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out)

**Directional correction.** The 3:20 p.m. review credited the sign of a perpendicular excess. The original split used two coordinate frames. Putting both angles in the same frame reassigned 4,257 of 7,416 pairs and gave perpendicular minus parallel of **−0.0175 ± 0.0911** canonical and **+0.0250 ± 0.0946** alternate, with statistical errors. The earlier directional credit is withdrawn. The main fit does not use orientation. [Directional audit](../DR4AN1_split_direction_null/RESULT.md) · [Version 2.0 erratum](../DR4RES1_results_deposit/DR4RES1_gaia_dr4_results_2026.tex)

## An independent galaxy-scale comparison

The project’s self-built DR4 stellar rotation curve put both of these central speeds inside the sealed bands for Form B and the dark halo predicted in advance. All speeds are in km/s.

| Radius | DR4 speed | Form B, canonical | Form B, alternate | Predicted halo |
|---|---:|---:|---:|---:|
| Solar radius | 229.1 ± 9.8 | 217.6–234.7 | 222.9–240.0 | 228.7–251.2 |
| 20 kpc | 202.5 ± 8.8 | 193.9–204.8 | 200.9–212.0 | 198.6–219.1 |

The frozen comparison returned **LEVEL** for both speeds and the 39-bin curve on both calibrations. Against a halo fitted to DR3, all five registered rows returned **NOT DIAGNOSTIC**. The two speeds are summaries of one rotation curve. Its solar value was already close to the earlier measurement of 229.0 ± 0.2 km/s with 2–5% systematic uncertainty. [Advance-halo scorer](../../dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/lfl1_score.out) · [DR3-fitted-halo scorer](../../dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/mwb1_score.out) · [Eilers et al.](https://arxiv.org/abs/1810.09466)

The separate release-day quasar-glide test preferred the predicted halo on both calibrations under its frozen primary rule. A later high-latitude cut gave LEVEL. Across the checked results, there is a close historical wide-binary forecast and a galaxy rotation curve consistent with the adopted theory. No independent registered comparison selected adopted Form B over its rival by this session’s cutoff. [Quasar result and sensitivity](../QAC1_quasar_solar_acceleration/RESULT.md) · [Final scoring ledger](../DR4LED1_result_ledger/LEDGER_dr4_2026_12_02_final.json)

## December 2 follow-up, 5:53 p.m. EST

The new DR4BT1 analysis put the same 7,416 binaries into nine groups by acceleration and astrometric fit quality (RUWE). Its design was post hoc relative to the original release result. Its decision rule was fixed before computing these group comparisons. Holding quality fixed, the excess rose toward lower acceleration by **2.87σ**. Holding acceleration fixed, it rose toward poorer quality by **4.56σ**. In the cleanest third (2,472 pairs), the mean excess above Newton plus measurement noise was **0.0102 ± 0.0149**, or **0.68σ**. A control simulation with only a quality-dependent velocity change also produced an apparent acceleration effect of 2.40σ, exceeding the frozen 2σ limit. The decision was **NO WORD on both calibrations**. These are statistical errors on subsets of the original measurement. The registered wide-binary decision remains **UNDECIDED**. [DR4BT1 result, commit bc8efca286](https://github.com/carlzimmerman/zimmerman-formula/blob/ee5160c0136ca3bc479794da992e2741e9f43c82/closure_2026_12_03/DR4BT1_boost_or_contamination/RESULT.md)

A separate post hoc check, DR4PMA1, used the change in each star’s proper motion from DR3 to DR4 as a companion indicator on the same 7,416 pairs. The team fixed its decision thresholds before examining the velocity excess and set its detector-validation thresholds after inspecting the detector. The validation and both controls passed. The mean binned excess was **0.0658 ± 0.0218** larger in the highest than lowest third of motion changes (3.02σ). Among the 2,897 pairs with both stars classed as quiet, the excess was **0.0204 ± 0.0139** (1.47σ). The frozen rule for the binned statistic returned **EXCESS FOLLOWS THE MOTION CHANGE**. For the fitted asymptote it returned **EXCESS INDEPENDENT OF THE MOTION CHANGE** on the canonical calibration and **MIXED** on the alternate. In the cleanest third by RUWE every statistic returned **MIXED**. The correlation gives evidence for a contribution associated with changing stellar motions. Its size depends on the observable, and it leaves the physical origin of the full velocity excess open. [DR4PMA1 scoring rules, commit c54187686a](https://github.com/carlzimmerman/zimmerman-formula/blob/01520df6a687e9d30c93a0b91f445041ed260e4d/closure_2026_12_03/DR4PMA1_motion_change_companion_test/FROZEN_CRITERIA.md) · [Scored output](https://github.com/carlzimmerman/zimmerman-formula/blob/89980463ec69118b559d6b97175905f24c663b49/closure_2026_12_03/DR4PMA1_motion_change_companion_test/pma1_results.out)

A separate veto using every one of 19 available DR4 multiple-star tables removed 222 pairs. The canonical fit remained 1.1375 on the 7,194 remaining pairs. Requiring both stars to pass the tighter RUWE < 1.15 cut gave 1.1300. Undetected companions can survive those cuts. [Multiple-star veto and sample counts](https://github.com/carlzimmerman/zimmerman-formula/blob/f7dc9cc9eed5d34bbc91a60d077d6d466960884a/closure_2026_12_02/TWV1_hidden_triple_veto_variant/RESULT.md)

A scan-angle quality veto removed 387 pairs and left the canonical ratio at 1.1375. The project’s frozen criterion found no contamination signal from that veto, the radial-velocity veto or their combination on either calibration. Each veto tests a particular source of contamination. [Veto scores and thresholds](https://github.com/carlzimmerman/zimmerman-formula/blob/e5945314724ea7c61d785d19e5d36dab460d541a/closure_2026_12_01/VET1_dr4_information_vetoes/RESULT.md#L195)

## Original July curves through the release estimator

A post-release replay of the July force functions found a seven-bin χ² of 16.45 for modified gravity and 3.09 for the half-strength modified-inertia prescription. Mock catalogues generated from the original July gravity curve returned a mean fitted amplitude of 1.1632 with 0.0382 catalogue-to-catalogue scatter on the native-seed model grid. The 1.137-versus-1.1375 comparison is an advance numerical match between a quoted physical target and a fitted observational amplitude. The seven-bin check and forward fit quantify the effect of that distinction. [Curves, original predictions and mock controls](JULY_CURVE_CHECK.md)
