# DR4TS1 inventory: what each companion-fingerprint test needs, what is on disk, and what earlier lanes already read

POST HOC lane, information only. **The registered Gaia DR4 wide-binary label stays UNDECIDED on both footings** whatever this
lane reads. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

Written before any criteria, script that forms a velocity, or forecast. The counts below come from `ts1_inventory.py`
(`ts1_inventory.out` / `.json`), which reads only separations, distances, latitudes, photometry, colours, flags and table
memberships: no proper motion, v_perp, vtilde or r_b is read or formed. No network.

## Samples on disk (found through DR4SX1, DR4PZ1 / DR4FA2 and DR4TD1)

| sample | file | pairs | used here |
|---|---|---|---|
| U: d < 250 pc, 0.3-100 kAU, no cut 12, no vtilde-error cut (DR4SX1) | `real_research/data/widebinaries/dr4_extract_bulk/sx1/sx1_sample_U.csv` | 23,524 (23,308 in 0.3-30 kAU; 14,899 at 0.3-2, 8,409 at 2-30, 3,592 at 5-30) | every test (headline) |
| V: 250-500 pc shell (ASX1 copy used by DR4PZ1 / DR4FA2 / DR4TD1) | `_external_data/dr4pz1_inputs/asx1_sample_V_copy.csv` (read only) | 27,418 (26,304 in 0.3-30 kAU) | T8 second reading only |
| registered catalogue (DP8's r_b) | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/wide_binaries_dr4.csv` | 7,416 | not re-read; U's 2-30 kAU part holds all 7,416 plus 993 more (DR4SX1) |

Per-star columns: `stage_A.npz` of each extract (source_id, parallax and errors, pm and errors, phot_g_mean_mag, bp_rp, ruwe,
ipd_frac_multi_peak, radial_velocity, radial_velocity_error, l, b); `AV_sfd98.npz` (SFD A_V per star); `stage_G_corr_primary.npz`
(parallax-pm correlations). The forward model is DR4TD1's `td1_lib.sky_cx` (DR4FA2's conditioned Newton skies + DR4TR1's companion
populations through DR4CS1's H4 detector model), imported read-only.

## Per test

| test | needs | on disk? | earlier lane on the same question (cite, do not redo) |
|---|---|---|---|
| T1 ridge vs photometric excess | G, bp_rp, distance (no velocity) | YES. U: 23,044 pairs in the ridge's colour range (-0.25 to 3.55); 5,649 with a star >= 0.35 mag above the ridge, 7,117 with both within 0.20 mag (wide 2-30 kAU: 2,321 / 2,703; close 0.3-2: 3,328 / 4,414) | DR4HC1 H1 (registered catalogue, flagged vs all others, pooled 2-30 kAU only): +2.44 sigma; departure X1: entirely inside the low-mass half. New here: a narrow-ridge comparison group, per separation bin, the close pool, and forecasts under both readings |
| T2 strict multiplicity veto, < 2 and > 5 kAU | every Gaia multiplicity entry or flag on disk | YES: the 19 DR4 `nss_ids` tables (`real_research/data/widebinaries/dr4_extract/nss_ids/*_ids.fits`; `bh_two_body_orbit` 0 rows, `nss_vim_fl` 1 row), DR3 `non_single_star` (via `dr4_extract_bulk/pma1/pma1_stars.npz`, column nss3), DR4 `ipd_frac_multi_peak`. NOT on disk: the DR4 `all_source_flags` non_single_star join named in the G5 fetch's GO (no file found); DR4 `phot_variable_flag`, `duplicated_source`. U pairs flagged: nss_ids any 927, DR3 non_single_star 195, ipd >= 1 2,809, union 3,756 (close 2,586, 5-30 kAU 504); clean close 12,313, clean 5-30 kAU 3,088 | DR4HC1 H3 (ipd, +0.93 sigma) and H4 (NSS-removed pairs, +2.87 sigma), DR4PMA1 step 3 (nss tables vs motion change), TWV1 (the published hidden-triple veto variant), DR4VAR1 (registered variants). New here: the union veto, read separately below 2 and above 5 kAU, with forecasts |
| T3 RV stability | rv_chisq_pvalue, rv_renormalised_gof, rv_amplitude_robust, rv_nb_transits (DR3 or DR4) | **NO.** Only radial_velocity and radial_velocity_error are on disk (both releases). | DR4HC1 H6 (pair RV differences, at low power); DR4RV1 (RV offset check); DR4VAR1's RV-screened rung "NOT IMPLEMENTED". **Needs the owner's GO** for a fetch of the RV variability columns |
| T4 core vs tail | vtilde per pair (the statistic itself) and the model population | YES | none splits core against tail per bin. DR4MV / NZ1 compare medians only |
| T5 pm change DR3 to DR4 as a veto | per-star motion-change significance S | YES: `pma1_stars.npz` (S, kscale, DR3 covariance) covers 23,302 of 23,308 U pairs; S_max > 3 in 1,025 (close 785, wide 240) | DR4PMA1: on the registered catalogue, excess follows the motion change, +3.02 sigma (top vs bottom S tercile); both-quiet +0.020 +- 0.014. New here: a veto (S_max > 3) on U, per bin and in the close pool, with a forward-model forecast (H4's DR3 and DR4 fitted motions) |
| T6 variability-induced movers | DR4 `nss_vim_fl` / DR3 `nss_vim_fl` | ON DISK but empty for this sample: DR4 table 1 row, DR3 `q2_nss_vim_fl.fits` 0 rows; **0 U pairs hit** | none. NO POWER by count (no fetch needed; a wider VIM fetch would need the owner's GO) |
| T7 identical twins | G, bp_rp | YES. Colour twins (abs d bp_rp <= 0.05): 2,138 in U; abs dG < 0.10: 1,032 (wide 265); abs dG >= 0.25: 395 (wide 103) | none |
| T8 latitude and extinction | b, SFD A_V, distance | YES. U: abs b < 20 deg 2,093 (wide 762), abs b >= 40 deg 11,494 (wide 4,114); median A_G estimate 0.078 vs 0.042 mag (low power expected). V: 3,180 vs 11,077, A_G 0.145 vs 0.060 | DR4HC1 H5 (distance, +0.52 sigma); DR4FA2 E6 (de-reddened); DR4TD2 (matched distance profile). New here: latitude split at matched distance and separation |

## Needs the owner's GO (nothing fetched)

1. T3: the RV variability columns (rv_chisq_pvalue, rv_renormalised_gof, rv_amplitude_robust, rv_nb_transits) for the U and V
   component stars.
2. T6 (optional): only if a wider VIM look-up is wanted; the tables on disk hold no U star.
3. T2 (optional): the DR4 `all_source_flags` non_single_star column named in the 12-02 G5 GO; not found on disk.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
