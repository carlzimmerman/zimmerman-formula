# MWD1 FROZEN CRITERIA: design B, an independent DR4-native disc-giant Milky Way curve scored by LFL1 and MWB1 unchanged

Frozen 2026-12-03 from `PREREG_DRAFT.md` design B (origin c66972bc4a), on the owner's words relayed verbatim
(`prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-03c_MWD1_DESIGN_B_FETCH.md`: "... yes to all i want my mac
cranking"). Written and committed alone, before any code of this run and before any row of design B's sample is read.
Choices the draft left open are marked [C1]-[C9] and listed in `DEPARTURES.md` as "chosen without the owner, for his
review". kappa = 1/2 and the share 5.41 FITTED; footings never pooled; not theory closed. Nothing here says the data
favour the framework. Self-built only. Adopts nothing.

## 0. Stated first

- The draft recommended no fetch for a decision. This lane's own power calculation (`odds/mwd1_ppower.out`) gives a
  preference word in about 0.14-0.18 of mocks at 1-2 % per point, whichever prediction is true. **The expected word is
  LEVEL on both footings.** The owner chose to run it.
- The SB1 DR4 curve is known to everyone writing this. Design B is therefore not blind to the neighbourhood of its
  answer. This sentence is printed beside its word.
- The word is INFORMATION beside SB1's. Decision 2026-11-25 gives row P2 one self-built analysis; this changes no
  registered label unless the owner decides otherwise.

## 1. Scorers (unchanged)

- `closure_2026_11_28/LFL1_like_for_like_milky_way/lfl1_score.py --score <file>`: the vector word per footing
  (FORM B PREFERRED at Delta >= +9, PREDICTED HALO PREFERRED at Delta <= -9, BOTH EXCLUDED, LEVEL), its four-R0 rule
  and its scalar rows.
- `closure_2026_11_24/MWB1_milky_way_dr4_scorer/mwb1_score.py --score <file>`: its rows.

Every word is printed with "self-built only" and the parameter line:
- form B: none fitted to a rotation curve;
- the predicted halo: none fitted to a rotation curve (best of four preset masses);
- both minimise the same census baryon scale;
- MWB1's NFW: two parameters fitted to DR3.

## 2. Frame (SB1's)

R0 = 8.178 kpc, z_sun = 0.0208 kpc, (v_x, v_y, v_z)_sun = (5.1, 247.3, 7.8) km/s in SB1's convention and code
(`closure_2026_11_25/SB1_self_built_dr4_curve/sb1_curve_a2.py`, functions `frame`, `to_cyl`), with check K2 (the solar
velocity round trip to 0.01 km/s).

## 3. Sample

1. **Cross-match** of DR4 rows (section 5) to the Zhang+23 catalogue [C4]. Zhang+23 positions are DR3 positions
   (J2016.0); DR4 positions are J2017.5.
   - Propagate each DR4 position back by 1.5 yr with its DR4 proper motion (linear, pmra as mu_alpha* / cos dec).
   - Match within 0.5 arcsec, nearest.
   - A Zhang star claimed by two DR4 rows keeps only the nearer; a DR4 row with no match is dropped.
2. **Zhang+23 quality:** `quality_flags < 8` (the catalogue's recommended "basic reliability cut"; the draft states
   no cut). Zhang parallax `w_Z = stellar_params_est[4] > 0`, and `w_Z / stellar_params_err[4] >= 5` [C5].
   Distance d = 1 / w_Z (mas -> kpc), as SB1 uses 1 / plx.
3. **Giants:** DR4 `logg` non-null with 0 <= logg <= 2.2 (the draft; SB1's range), and
   phot_bp_mean_mag - phot_rp_mean_mag >= 1.0 [C2].
4. **Velocities:** DR4 proper motions and DR4 `radial_velocity` / `radial_velocity_error` for every star (one RV
   system). No astrometric quality cut, as SB1 (A2.4) [C7].
5. **Disc sample:** SB1's cuts with one replacement.
   - |v_z| < 100 km/s; (|z| < 1 kpc or |z| / R < tan 6 deg); within +-30 deg of the Sun-centre line; R > 6 kpc.
   - SB1's [alpha/Fe] < 0.12 becomes Zhang [Fe/H] >= -0.6, because DR4 XP gives no alpha [C6].

## 4. Estimator: SB1's Ou+24 Eq. 5 with three repairs

v_c^2 = <v_phi^2> - <v_R^2> (1 - R / HNU - R / h) - T, with HNU = 3 kpc. Moments are corrected for the measurement
covariance by SB1's 50-sample Monte Carlo per star: proper motions with their correlation, d from w_Z +- its error
(w_Z floored at 0.01 mas as SB1), RV with its error.

- **Repair 1 (the DR4 defect):** h = -1 / slope of ln<v_R^2> against R, fitted only over bins with R <= 27.5 kpc
  and N >= 20. If the slope is >= 0, h = infinity and this is printed.
- **Repair 2 (the cross term):** T per bin = <v_R^2> - <v_z^2> (the spherical-alignment value). Brackets: T = 0,
  and T = R x a, with a the OLS slope of (v_R v_z - C_Rz) against z over the bin's stars with w_Z / err >= 5. This
  is the measured value as in `map/mwd1_budget.py` (sha256 5c89514f...6923), section 2f.
- **Repair 3:** the covariance correction kept; the five lowest parallax-S/N stars per bin removed as a bracket.
- **Bins:** 0.5 kpc wide from R = 6 kpc, widened outward until each holds at least 20 stars; each bin's R is its
  stars' mean R. Only bins with R <= 27.5 kpc are passed to the scorers.
- **Errors:** 100 bootstrap resamples of the stars (seed 20261203; the edges held), 16th / 84th percentiles.

## 5. Data and queries

**(a) Zhang, Green & Rix 2023, v1.2.** Zenodo record 7811871; the concept record 7692680 redirects to it.
- The ten `stellar_params_catalog_0[0-9].h5` (1.469 GB each, 14.7 GB), each checked against Zenodo's md5.
- The covariance files (26 GB) are not fetched: `stellar_params_err` gives each star's parallax error [C1].
- Kept in a folder outside the repo; read with Python `-I` from scripts kept elsewhere.

**(b) Gaia DR4, `gaiadr4.gaia_source`, logged-in TAP, through the release-day session only.**

- **Columns:** source_id, ra, dec, l, b, parallax, parallax_error, tentative_parallax_bias, pmra, pmdec, pmra_error,
  pmdec_error, pmra_pmdec_corr, radial_velocity, radial_velocity_error, phot_g_mean_mag, phot_bp_mean_mag,
  phot_rp_mean_mag, ruwe, logg, mh, distance_gspphot.
- **WHERE** [C2, C3]:
  `radial_velocity IS NOT NULL AND ABS(b) < 15 AND (phot_bp_mean_mag - phot_rp_mean_mag) >= 1.0 AND (logg < 3.0 OR logg IS NULL)`
- **First, one COUNT query** with that WHERE. If it exceeds 20,000,000 the fetch stops and waits for the owner.
- **Chunks:** 16 ranges of source_id by HEALPix level-12 index (the top bits of source_id). Chunk k covers
  `source_id >= k * 12582912 * 34359738368 AND source_id < (k + 1) * 12582912 * 34359738368`, k = 0..15. A chunk over
  a job's row cap is split in halves (transport only).
- Files go outside the repo, with sha256 and row counts logged.
- A renamed column is mapped by meaning from ESA's published data model, and the mapping is logged. This covers
  `logg` (if it is published only as, e.g., `logg_gspphot`) and `tentative_parallax_bias` (applied with the sign the
  data model states, as a correction to the parallax).
- No other table is queried.

## 6. Gates before any velocity of the sample is read

- **G1, distance scale.** Use the cross-matched giants of section 3 items 1-3, before any disc cut and before any
  velocity. Take those with DR4 corrected parallax / parallax_error > 10.
  - The median of (corrected parallax x d) must lie in [0.97, 1.03].
  - With fewer than 100 such stars G1 reads NOT EVALUABLE.
  - If it fails or is not evaluable: NO VERDICT (DISTANCE SCALE), with the as-computed word printed after it.
  - Stated: Zhang's parallax uses the DR3 parallax as a measurement, so this gate is partly circular. It checks
    the scale, not independence.
- **G2, mock test (known answer)** [C8]. agama is not installed and none is installed tonight, so this is the weaker
  test, stated beside the word.
  - **Inputs:** the real sample's sky positions, magnitudes and errors (no velocities). True distances are drawn so
    that the observed w_Z scatters by its error about the truth.
  - **Velocities:** a Gaussian velocity ellipsoid, sigma_R(R) = 35 km/s exp(-(R - 8.178) / 20 kpc),
    sigma_phi^2 / sigma_R^2 = 0.5, sigma_z = 0.6 sigma_R, no tilt. The mean v_phi comes from the Jeans equation
    (section 4 with T = 0) with nu proportional to exp(-R / 3 kpc). Noise is added with each star's errors.
  - **Three truths:** form B canonical at s = 1; the 1.17e12 predicted halo at s = 0.895; and SB1's DR4 diagnostic
    curve shape (`dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/diag_h_fit_lt_34p5/`).
  - **Realisations:** 20 per truth.
  - **PASS:** the mean per-bin bias is <= 0.5 % of V inside 22 kpc and <= 1/3 of the claimed sigma_stat beyond, and
    the pull standard deviation is between 0.8 and 1.25 in every zone of `map/BUDGET.md`.
  - **FAIL:** NO VERDICT (KNOWN ANSWER), with the as-computed word printed after it.
- **Twins (each must bite).**
  - **T1:** the form B mock file must not read PREDICTED HALO PREFERRED, and the halo mock must not read FORM B
    PREFERRED (LFL1 unchanged).
  - **T2:** MUTATE v_phi x 1.02 must move every bin's V by 2.0 +- 0.2 %.
  - **T3:** a 5-star bin injected at R = 60 kpc must move no bin at R <= 27.5 kpc by more than 0.2 km/s (repair 1
    bites; the frozen SB1 rule fails this, which is shown).
  - **T4:** a noise-free file on this sample's bins equal to form B canonical at s = 0.895, with 1 % errors and no
    normalisation term, must read FORM B PREFERRED with LFL1. With `LFL1_MUTATE=1` it must read PREDICTED HALO
    PREFERRED (the swap is detected).
- **R1, code-path rehearsal on existing data** [C9]. The run's code, with repairs 1-3 switched off and SB1's
  NMIN = 5, run on SB1's own input (Ou+24's catalogue with the SPM1 DR4 proper motions), must reproduce
  `closure_2026_11_25/SB1_self_built_dr4_curve/sb1_dr4.json` to 1e-6 km/s. No DR3 fetch is made.

## 7. Measurement file (MWB1 schema) and brackets

- `id` "MWD1 design B self-built (Gaia DR4 RVS giants, Zhang+23 XP distances)"; `R0_kpc` 8.178; `gaia_release`
  "DR4"; `curve.R`, `curve.V` from section 4.
- `curve.sigma_stat` per bin = the bootstrap half-width in quadrature with the bin-to-bin systematic. That
  systematic is half of |V_a - V_b| for each bracket pair, combined in quadrature over the three pairs:
  - cross term 0 vs measured;
  - wedge +-15 vs +-45 deg;
  - HNU 2.5 vs 3.5 kpc.
- `curve.norm_frac` = the quadrature of the median over bins of the relative half-range of each coherent pair:
  - R0 8.122 vs 8.275 (v_y scaled to keep the solar angular velocity);
  - v_y +-3 km/s;
  - h at its bootstrap 16 / 84 %;
  - distances x 1.02 vs x 0.98.
- `curve.R_stretch_frac` 0.0.
- **Scored once.** The file is scored once by each scorer.
- **FRAGILE brackets.** The word is FRAGILE if any of these changes it, each scored as a separate file at no weight:
  - each bracket above;
  - |z| < 0.5 kpc;
  - distances from DR4 `distance_gspphot` instead of Zhang;
  - Zhang's logg in place of DR4's;
  - `quality_flags == 0`;
  - the five-lowest-S/N trim.
- **Variant at no weight:** random errors only.

## 8. What is reported

- Per footing:
  - LFL1's vector word with chi2 for form B, the four halo masses and the fitted NFW (information), Delta and the
    four-R0 rule;
  - the scalar rows;
  - MWB1's rows;
  - FRAGILE or not;
  - G1, G2, T1-T4 and R1.
- Counts at every cut, in total and per bin.
- The post hoc odds of `odds/mwd1_odds.py` on the new file, printed as information.
- The line "self-built only; not blind to SB1's curve; expected word LEVEL (preference chance about 0.14-0.18)".
- A third-party DR4 curve, if one appears before the result, is scored by LFL1 as a published analysis, labelled
  "published, independent", and printed beside the self-built word.
- **Lean, before any deposit:** a certificate of the word rule as applied and of G1 / G2's PASS rules, with a twin
  that must fail.
- Nothing is deposited without the owner.

## 9. Order and stop rules

1. This file is committed alone.
2. Then `DEPARTURES.md` and the GO line.
3. Then the Zhang download, the code, R1, the twins, and G2 on positions only.
4. Then the TAP COUNT, the chunks, the cross-match and G1.
5. Then velocities, the curve, the brackets, the file and the scores.

Stop rules:
- **Free disk:** at under 150 GB, stop and report.
- **Machine:** nice 10, at most 6 workers, checkpointable; DR4CS1 has priority.
- **ESA bulk files:** none are used.
- **Login:** if the release-day session's login is not live, every step that needs no DR4 row is done and the lane
  stops for the owner.
