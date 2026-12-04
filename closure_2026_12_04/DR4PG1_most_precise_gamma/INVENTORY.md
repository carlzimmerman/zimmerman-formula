# DR4PG1 stage 0: inventory of gamma-type estimates on the Gaia DR4 wide binaries (no new number)

POST HOC with respect to the Gaia DR4 release; information only. Every number below is quoted from the file named in its row
(paths relative to the repository root); this lane computed none of them. kappa = 1/2 and 5.41 FITTED. Footings never pooled.
Rule 6 and P9 stay ADOPTED. The registered Gaia DR4 label stays UNDECIDED on both footings. Adopts nothing.

RES1 = `closure_2026_12_02/DR4RES1_results_deposit/ledger/LEDGER_DR4RES1.md` (it quotes the release-day outcome map).
"can / alt" = canonical / alt footing. Rows 28-33 are r_b-type levels, not gamma; they are listed because later lanes compare
them with template levels.

| # | lane (file) | method | sample | value (can / alt) | error | what limits it | own checks |
|---|---|---|---|---|---|---|---|
| 1 | registered primary (RES1) | frozen `fit_gamma`, level anchored at high acceleration | 7,416 pairs, 2-30 kAU, < 250 pc | gamma-hat 1.1375 / 1.1575 | sigma_fit 0.0475 / 0.0487; sigma_b 0.0629 / 0.0572 | statistics plus systematic (b) 0.041 / 0.030 | gate PASS; label UNDECIDED |
| 2 | DR4CS1 (`closure_2026_12_03/DR4CS1_shell_250_500pc/RESULT.md`) | the same frozen fit | 13,111 pairs, 250-500 pc | 1.0525 / 1.0450 (Newton reference 0.9793 / 0.9788) | sigma_tot 0.0365 / 0.0405 | anchored level absorbs a ~6 % level | gate and twins PASS; UNDECIDED |
| 3 | DR4UG1 (`closure_2026_12_03/DR4UG1_combined_gamma_empirical_error/RESULT.md`) | random effects over 8 sky regions plus tau_emp | 20,527 pairs | Delta +0.109 / +0.102 | 0.047 / 0.037 | between-subsample scatter (tau 0.107 / 0.073) | T1 FAIL alt, T2-T4 PASS, second path PASS |
| 4 | DR4UG1 (iii) | one fit on the union | same | gamma-hat 1.0750 / 1.0800 | 0.024 | statistical only | - |
| 5 | DR4JM1 (`closure_2026_12_03/DR4JM1_joint_boost_companion_model/RESULT.md`) | per-pair likelihood: flat k, eccentricity, companion f per RUWE tercile, A | U, 23,308 pairs, 0.3-30 kAU | A(TP6) +0.53 / +0.44 | +0.31/-0.21; +0.25/-0.16 | misfit; A trades with k (corr -0.56) | GOF fails (p < 0.02); twins a, c, d FAIL; second path FAIL; twin b PASS |
| 6 | DR4JM1 | same | same | A(THAT) +0.26 / +0.26; A(G018t) +0.94; A(BL) +0.18 / +0.13 | +0.14/-0.11; +0.42/-0.34; +0.09/-0.09 | same; k = 1.038 +- 0.005 | same |
| 7 | DR4JM1 information row | same | registered 7,416 | A(TP6) +0.51 / +0.41 | +0.44/-0.48 | - | - |
| 8 | DR4JM1 information row | same | theta >= 4 arcsec, 18,481 | A(TP6) +0.65 / +0.56 | +0.29/-0.20 | - | - |
| 9 | DR4SR1 (`closure_2026_12_03/DR4SR1_slight_rise_templates/RESULT.md`) | binned r_b, flat offset plus A x template | U, 12 bins 0.3-30 kAU | A(TP6) 0.81 / 0.66; THAT 0.43 / 0.38; G018t 1.17; BL 0.26 / 0.21 | 0.32 / 0.26; 0.17 / 0.15; 0.49; 0.10 / 0.08 | companions (corr -0.97) | twins PASS; with companions free TP6 1.04 +- 1.38 |
| 10 | DR4UX1 (`closure_2026_12_03/DR4UX1_union_rise_with_separation/RESULT.md`) | same template fit, joint | U + V | A(TP6) 1.12 / 0.91; THAT 0.59 / 0.52; G018 1.53; BL 0.36 / 0.30 | 0.21 / 0.18; 0.11 / 0.10; 0.31; 0.07 / 0.06 | companions (TP6 2.53 +- 0.89 with companions free) | twins a, b, d PASS |
| 11 | DR4UX1 | V alone | V | A(TP6) 1.38 / 1.12 | 0.29 / 0.24 | same | - |
| 12 | DR4UX2 (`closure_2026_12_03/DR4UX2_far_pool_30_100_kau/RESULT.md`) | far-pool template fit | 2-100 kAU | A(TP6) 0.71 | 0.28 | twins | NO WORD (TWM, TWV2 FAIL) |
| 13 | DR4CP1 (`closure_2026_12_03/DR4CP1_clean_pairs_rise_test/RESULT.md`) | clean set, TP6 amplitude, free offset | U 1,676 + V 1,885 | 1.10 / 0.83 | 0.66 / 0.52 | small N | NO WORD (TWn, TWm FAIL) |
| 14 | DR4CP1 | contamination ladder R0 | U + V | R0 +0.0167 | 0.0211 | extrapolation | second path PASS |
| 15 | VET1 (`closure_2026_12_01/VET1_dr4_information_vetoes/RESULT.md`) | frozen fit after vetoes | 7,029; 7,060; 6,828 | 1.1375 / 1.1425; 1.1375 / 1.1625; 1.1500 / 1.1575 | 0.046-0.050 | - | no contamination signal from the veto |
| 16 | DR4VAR1 (`closure_2026_12_03/DR4VAR1_registered_reported_variants/RESULT.md`) | registered variants | 4,994-7,909 | 1.1075-1.2225 | 0.0425-0.0688 | cut definitions | twins PASS |
| 17 | DR4NZ1 (`closure_2026_12_03/DR4NZ1_noise_inflation/RESULT.md`) | gamma-hat minus noise bias | 7,416 | 1.1289 / 1.1491 | - | noise bias +0.0086 | NOISE NEGLIGIBLE |
| 18 | DR4PMA1 (`closure_2026_12_03/DR4PMA1_motion_change_companion_test/RESULT.md`) | frozen fit by motion-change group | 2,897 / 4,519 | 1.1775 / 1.1275; 1.1175 / 1.1600 | 0.078 / 0.076 | additive velocity | - |
| 19 | DR4BT1 (`closure_2026_12_03/DR4BT1_boost_or_contamination/RESULT.md`) | frozen fit by RUWE third | cleanest third 2,472 | 1.065 / 1.0775; top third 1.345 (can) | 0.065 / 0.059; 0.085 | companions | NO WORD (T2m FAIL) |
| 20 | DR4HC1 (`closure_2026_12_03/DR4HC1_hidden_companion_diagnostics/RESULT.md`) | RUWE top minus bottom | 2,472 each | difference +0.28 (can) / +0.18 (alt) | 0.11 | - | - |
| 21 | DR4CT1 (`closure_2026_12_03/DR4CT1_angular_contamination_map/RESULT.md`) | level free / fixed | 7,416; shell 9,564 | 1.1375 / 1.1500; shell 1.0675 / 1.0525 | 0.046 / 0.048; 0.033 | angular | NO WORD (TS, TC FAIL) |
| 22 | DR4NF1 (`closure_2026_12_03/DR4NF1_near_far_split/RESULT.md`) | shell halves | near / far | 1.1525 / 1.1475; 0.9750 / 1.0025 | - | - | trend twin weak |
| 23 | DR4EST1 (`closure_2026_12_03/DR4EST1_estimator_anatomy/RESULT.md`) | Delta with k free or k = 1 | 250 pc / shell | k free +0.136 / +0.154 and +0.085 / +0.075 | 0.021-0.048 | normalisation | NO WORD (TW-M FAIL) |
| 24 | DR4ML1 (`closure_2026_12_03/DR4ML1_mass_scale_self_calibration/RESULT.md`) | Delta after mass calibration | U / V | U +0.091 / +0.098; V +0.092 / +0.080 | 0.018-0.041 | companion twin reads SURVIVES | NO WORD (TW-D FAIL) |
| 25 | DR4ML1 | within-class rise | U + V | +0.040 | 0.007 | - | second path PASS |
| 26 | DR4TR1 (`closure_2026_12_03/DR4TR1_hidden_triples_forward_model/RESULT.md`) | data minus central companion population | 250 pc | gamma-hat excess +0.097 / +0.110 | 0.046 / 0.047 | companion model | NO WORD (3 twins FAIL) |
| 27 | DR4BF1 (`closure_2026_12_03/DR4BF1_bright_versus_faint_pairs/RESULT.md`) | brightest third | - | Delta +0.033 / +0.049 | 0.040 / 0.043 | TW2 FAIL | - |
| 28 | WMC1 (`closure_2026_12_03/WMC1_wide_binary_mass_calibration/RESULT.md`) | r_b level before / after mass correction | 7,416 | +0.0452 -> +0.0458 | 0.0094 | 61.5 % of pairs extrapolated | NO WORD (T1, T2 FAIL) |
| 29 | DR4EC1 (`closure_2026_12_03/DR4EC1_eccentricity_law_from_angles/RESULT.md`) | r_b at measured alpha | U close pool | +0.0685 | 0.0075 | eccentricity law | NO WORD (TA FAIL) |
| 30 | DR4OF1 (`closure_2026_12_03/DR4OF1_flat_offset_anatomy/RESULT.md`) | flat offset, then residual | U + S | +0.090 -> +0.029 -> -0.024 | 0.004 / 0.008 / 0.012 | eccentricity | PARTLY IDENTIFIED |
| 31 | DR4FA1 / DR4FA2 (`closure_2026_12_04/`) | near-far difference D_UV | U against V | +0.0734 / +0.0741 | 0.0130 / 0.0131 | - | FA2 SURVIVES EVERY CHECK |
| 32 | DR4TD1 (`closure_2026_12_04/DR4TD1_distance_trend_and_companion_model/RESULT.md`) | level extrapolated to zero distance | wide pool | +0.0163 | 0.0143 | TP6 separation 2.2 / 2.7 sigma_eff | Q1 NO WORD |
| 33 | DR4TD2 (`closure_2026_12_04/DR4TD2_matched_distance_profile/RESULT.md`) | matched zero-distance limit | 100-500 pc | -0.0195 | 0.0311 | extrapolation | TP6 NOT SEPARABLE (no power) |

## Forecast and power lines already in the record (quoted)

- DR4CP1: a true TP6-size boost under DR4OF1's companion population "is recovered as RISE SURVIVES in only 18 of 100 skies".
- DR5F1 (`closure_2026_12_03/DR5F1_dr5_forecast_and_design/RESULT.md`): the best DR5 design detects TP6 under companions "in at
  most 22 / 31 of 100 skies (canonical / alt) at DR4's between-sample scatter (tau 0.018)"; "DR5 can decide a slight boost
  (>= 80 with FA <= 5 at tau 0.018): canonical NO, alt NO". DR5F1 gives no 3-sigma Newton-versus-TP6 or
  Newton-versus-band-floor forecast for gamma-hat; it says the registered gamma-hat rows are not re-forecast there. The DR5
  pre-registration (`prep_2026/gaia_dr5_prep/PREREGISTRATION_DR5_CLEAN_SUBSET.md` section 4) states that its SUPPORTED word
  needs sigma <= about 0.024 (about 15,000-20,000 clean pairs).
- DR4JM1: inside its own model a full TP6 is separated from zero at 3 sigma in about 98 % of skies (those skies carry none of
  its misfit).
- Epoch-astrometry screen (`closure_2026_12_03/DR4EA1_epoch_astrometry_companion_screen_DRAFT/PREREGISTRATION_DRAFT.md`): the
  screen "cannot separate Newton from a 10 % boost at 3 sigma" and removes about 13-29 % of the companion-induced excess.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
