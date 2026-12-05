# DR4TS1 frozen criteria: companion fingerprints inside the DR4 wide-binary pipeline (eight split tests)

**POST HOC, INFORMATION ONLY. The registered Gaia DR4 wide-binary label stays UNDECIDED on both footings whatever this lane
reads.** Earlier lanes saw these velocities; nothing here is blind. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6
and P9 stay ADOPTED. Adopts nothing. No sentence of this lane may say the data confirm, support, rule out, prove, favour or close
anything. Both readings (a gravity boost; hidden companions) are given at equal strength, with what cuts against each.

Committed ALONE, before any script that forms a velocity in this lane. Before this file only the velocity-free inventory was
run (`INVENTORY.md`, `ts1_inventory.out`, commit 1d6fddbaf8). Owner's priority: `closure_2026_12_05/OWNER_DECISION_2026-12-05_PRIORITISE_GAMMA.md`.

## 0. Eight tests, all reported

Eight tests are named (T1-T8). All eight are reported whatever they read. T3 cannot run (its columns are not on disk: **needs the
owner's GO**, nothing is fetched). T6 has 0 flagged pairs on disk and reads NO POWER by count. Six are evaluated on r_b (T1, T2,
T4, T5, T7, T8), with T2 read in two separation ranges and T8 also on the 250-500 pc shell (T8b, information). Multiple
comparisons: each word is given with its nominal significance; the RESULT counts how many of the evaluated comparisons sit more
than 2 sigma from each reading and states how many a chance 5 % per comparison would give. No correction is applied to the words.

## 1. Sample, statistic, pools, errors

- **Sample U** (headline): `real_research/data/widebinaries/dr4_extract_bulk/sx1/sx1_sample_U.csv` (23,524 pairs, d < 250 pc,
  DR4SX1's sample), restricted to 0.3 <= s < 30 kAU (23,308). Sample V (T8b only): `_external_data/dr4pz1_inputs/asx1_sample_V_copy.csv`.
  Loaded through `fa2_lib.load` / `fa2_lib.transformed2` (a = 1, b = 0), imported read-only.
- **Statistic: the record's r_b** = median(vtilde < 6 in the bin) / model median - 1, the model = DR4SX1's extension of DP8's
  model population (`SX.SM.extended_model("thermal")`), bins EDGES_W = 0.3, 0.5, 0.75, 1, 1.5, 2, 3, 5, 7, 10, 15, 20, 30 kAU (12
  bins; DR4SX1 / DR4PZ1 `rb_fast`).
- **Newton reference (REF):** the 64 conditioned Newton + Gaia noise + perspective skies of DR4PZ1 / DR4FA2 (seeds
  `PZ.SEED_SKY[t] + k`, k = 0..63), regenerated here through this lane's sky function. For any pair mask g and bin b:
  mu_REF(g, b) = mean over the 64 skies of r_b, s_REF(g, b) = their SD. **Excess** Delta(g, b) = r_b(g, b) - mu_REF(g, b).
- **Pools:** close 0.3-2 kAU (5 bins), wide 2-30 kAU (7 bins), far5 5-30 kAU (5 bins). Pooled excess
  P(g) = sum_b w Delta / sum_b w with w = 1 / s_REF(g, b)^2 over bins of the pool holding >= 20 pairs of g (velocity-free weights).
- **Split statistic:** DD = P(A) - P(B), A = the group companions predict to carry more excess.
- **Errors (data):** bootstrap over pairs, B = 200 (seed 20261205700 + test index), resampling A and B independently with the
  weights held fixed; sigma_data = sqrt(sigma_boot^2 + sigma_MC^2), sigma_MC from the REF means (SD / 8 per bin, propagated
  through the weights, A and B in quadrature).
- Per-bin DD with bootstrap errors is reported for every test (information).

## 2. The tests (every split defined without velocities)

On every sky the split is formed from that sky's own observables wherever the forward model has them (rule M):
photometry G + dG (dG = the H4 blend lift; zero on skies without companions), distance = the sky's builder distance, colours =
the data's (the model has no colour term), multiplicity = data flag OR the sky's H4 astrometric-detection flag (`nss`, false on
skies without companions), motion change = the sky's own S (noise always, companion term where present). On the data the same
definitions use the data's columns.

- **T1 ridge vs photometric excess.** M_G = G - 5 log10(dist / 10 pc) per star. Ridge: median M_G of all stars of the sample's
  0.3-30 kAU pairs in bp_rp bins of 0.1 mag from -0.5 to 5.0 (bins with >= 20 stars), linear interpolation between bin centres,
  rebuilt on every sky from that sky's photometry. dM = M_G - ridge(bp_rp). A = at least one star dM <= -0.35 mag; B = both
  stars abs(dM) <= 0.20 mag; others (and stars outside the ridge's colour range) excluded and counted. Headline: DD on the wide
  pool. Close pool: information. (DR4HC1 H1 used the same ridge recipe on the registered catalogue with B = all unflagged.)
- **T2 strict multiplicity veto.** Data flag for a pair: either star in any of the 19 DR4 `nss_ids` tables on disk (source_id,
  and source_id_secondary where the table has it), or DR3 non_single_star > 0 (`pma1_stars.npz` nss3), or DR4
  ipd_frac_multi_peak >= 1. A = flagged, B = clean. **Two headline readings: DD on the close pool and DD on far5.** The kept
  (clean) excess P(B) in each range is also reported. Sub-flags (nss_ids only, DR3 only, ipd only): information.
- **T3 RV stability:** NOT RUN (columns not on disk). Needs the owner's GO.
- **T4 core vs tail (not a split).** Per bin: core = r_b; tail = mean over q in {0.85, 0.90, 0.95} of
  Q_q(vtilde < 6 in the bin) / Q_q(model vtilde < 6 in the bin) - 1. S4(b) = [tail - mu_REF(tail)] - [core - mu_REF(core)].
  Pooled S4 with w = 1 / SD_REF(tail - core)^2. Headline: S4 on the wide pool, all pairs. Close pool and the pooled core and tail
  excesses separately: information. Companions are expected to raise the tail more than the core (S4 > 0); a boost moves both.
- **T5 motion change DR3 -> DR4 as a veto.** Data: per-star S from `pma1_stars.npz` (DR4PMA1's calibrated motion-change
  significance; DR4PMA1 criteria c54187686a). A = S_max > 3 (either star), B = S_max <= 3; pairs with a star missing in
  `pma1_stars.npz` are excluded from T5 (count reported). Headline: DD on the wide pool; the kept excess P(B) and the close pool:
  information. Sky S per star: S = |z + L3^-1 dmu / sqrt(k)|, z ~ N(0, I_2), L3 = Cholesky of the star's DR3 pm covariance, k =
  its kscale (both from `pma1_stars.npz`), dmu = (pm4 - pm3) x a_mas x fac from H4's `relative_orbit_fit` for stars with a
  companion, 0 otherwise.
- **T6 variability-induced movers:** 0 pairs flagged on disk: NO POWER by count, no forecast.
- **T7 identical twins.** Colour twins: both bp_rp finite and abs(bp_rp1 - bp_rp2) <= 0.05. Among them A = abs(dG) >= 0.25 mag,
  B = abs(dG) < 0.10 mag (G as observed on that sky). Headline: DD on the wide pool; close pool: information. P(B) (the twin
  pairs, where a photometric mass-scale error cancels) is also reported.
- **T8 latitude and extinction.** A = abs(b_gal) < 20 deg (low latitude), B = abs(b_gal) >= 40 deg (high latitude). Matched at
  distance and separation: cells = r_b bin (observed s) x catalogue-distance quintile of the sample's 0.3-30 kAU pairs; in each
  cell the larger group is randomly subsampled to the smaller one's count (seed 7); DD from the matched groups. Seeds 7-16 for the
  spread (seed 7 the headline). Headline: wide pool. Information: A_G estimate (0.83 A_V,SFD (1 - exp(-d abs(sin b) / 125 pc)),
  mean of the two stars) top vs bottom tercile, same matching. **T8b:** the same on sample V with V's own REF (information; it has
  its own forecast and word).

## 3. Forecast before data (mock skies; committed before any data number)

Forward model: `td1_lib` (DR4TD1, read-only) through this lane's sky function `ts1_lib.sky_y`, a copy of `td1_lib.sky_cx` that
also returns each star's H4 `nss` flag and DR3-window motion `pm3`, accepts a planted template with any g_inf, and accepts truth
masses (LEAK). Families (U / V sky counts):

| family | content | U | V |
|---|---|---|---|
| REF | Newton + noise + perspective, the 64 reference seeds | 64 | 64 |
| N | Newton, fresh seeds (known answer KA1) | 32 | 16 |
| C / HI / LO | Newton + DR4TR1's companion population, central and corners | 32 / 16 / 16 | 16 / 8 / 8 |
| Tc1 / Ta1 | declared shape at g_inf 1.0725 (canonical a0 9.3603e-11) / 1.0900 (alt a0 1.1312e-10), no companions | 16 / 16 | 8 / 8 |
| Tc2 / Ta2 | declared shape at g_inf 1.1375 (canonical) / 1.1575 (alt), no companions | 16 / 16 | 8 / 8 |
| LEAK | Newton, truth masses from extinction-corrected G (FA2's E6 A_G), observed masses from G as observed (T8 only, information) | 16 | 8 |

The declared shape: velocity factor `wbp.gamma_of_y(G M_t / r3^2 / a0, g_inf, wbp.y_extN(a0))` at the true 3-D separation r3
(DR4TD1's TP6 template with g_inf as a parameter). a0 is passed as 9.3603e-11 / 1.1312e-10 (the pipeline's constants round these to
9.36e-11 / 1.13e-10; the difference is below 0.1 %). Footings are never pooled. Seeds: seed = 20261205000 + 100000 SIDX + 1000 FAM
+ k; orbit/noise draws `PZ.base_draws(GLs, seed)`, re-draw stream rng([seed, 77, 0]), companions rng([seed, 500 + FAM]), T5 noise
rng([seed, 900]).

Every sky is analysed exactly as the data (rule M; REF subtracted with the sky's own masks). Per test and family: mean mu and SD
over skies of the headline statistic Y (DD or S4). **Separation** between the boost reading (template k) and the companion
reading (central C): sep_k = abs(mu_Tk - mu_C) / sqrt((SD_Tk^2 + SD_C^2) / 2). **sep_k < 2: NO POWER** for that template (the
data number is still reported, as information, with that label). HI / LO give the companion bracket (information).

## 4. Checks (before any word; a failed K stops the lane, a failed KA or twin gives that test NO WORD)

- K1: the 64 REF skies of U and V equal DR4PZ1's stored H0 skies (`_external_data/dr4pz1_inputs/asx1_skies_{U,V}.npz`) in s and
  vtilde (float32 comparison as DR4FA2's K1): 64 / 64 each.
- K2: `ts1_lib.sky_y` equals `td1_lib.sky_cx` bit for bit (vtilde, s, fail, unconditioned count) on 2 skies with no companion and 2
  with population C, per sample.
- K3: the data's r_b of all U pairs in the 12 bins equals DR4SX1's `sx1_results.json` measured 'all' values to 1e-9.
- KA1 (Newton, no companions): on the N family every headline statistic has abs(mean) <= 3 SEM.
- KA2 (companions recovered): on the C family T1 (wide), T2 (close and far5) and T4 (wide) have mean > 0 at >= 3 SEM.
- TW-S (data twin, per split test T1, T2 both ranges, T5, T7, T8): the split label permuted among the test's eligible pairs (seed
  11, group sizes kept): abs(DD) / sigma_data < 2. Seeds 11-30: the fraction beyond 2 sigma is reported.
- TW-4 (T4 twin): on the N family, vtilde x 1.10 changes the mean S4 by less than 0.005 in absolute value (a pure scale moves
  core and tail alike).

## 5. Words (once per test and template; frozen)

For a test with power against template k: z_C = (Y_data - mu_C) / sqrt(sigma_data^2 + SEM_C^2) and
z_T = (Y_data - mu_Tk) / sqrt(sigma_data^2 + SEM_Tk^2).
- abs(z_C) < 2 and abs(z_T) >= 2: **SPLIT AS COMPANIONS PREDICT**
- abs(z_T) < 2 and abs(z_C) >= 2: **SPLIT AS A BOOST PREDICTS**
- otherwise: **BETWEEN** (qualified "within 2 sigma of both" or "more than 2 sigma from both, on the companion / boost side")
- sep_k < 2: **NO POWER** (data number given as information)

Words are given per template (Tc1, Ta1, Tc2, Ta2), footings separately. T8's LEAK forecast is information (no word). The
companion reading has companions and no boost; the boost reading has a boost and no companions; the real sky could hold both,
and a BETWEEN reading is what a mixture predicts.

## 6. Budget, departures, outputs

At most 2 processes, `caffeinate -i nice -n 17`, under 2 GB each; memory >= 30 % free and disk >= 154 GB free before each heavy
stage. Work files in `work/` (git-ignored, under 2 GB). If time runs short, sky counts are cut in a departure committed before the
affected stage, keeping T1, T2 and T4. Commit order: these criteria alone; code; forecasts (`ts1_forecast.out` / `.json`); one
data run (`ts1_data.out` / `.json`); `RESULT.md`. Any change goes in DEPARTURES.md, committed alone before use, stating which
numbers had been seen. No network, no fetch.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
