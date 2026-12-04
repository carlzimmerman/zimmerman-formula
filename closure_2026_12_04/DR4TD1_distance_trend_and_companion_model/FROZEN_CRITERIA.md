# DR4TD1 frozen criteria: does the ordinary-companion model predict the distance climb, and what is left at zero distance?

**Status: FROZEN when this file is committed alone, before any code that forms a model-against-data comparison.**
POST HOC, not blind, information only. No registered label changes; the registered DR4 wide-binary labels and DR4CS1's word
stay UNDECIDED on both footings. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts
nothing. No sentence in this lane may say the data confirm, support, rule out or close anything. Data and models on disk
only; no network.

## 0. What was known before this file (disclosed in full)

- **DR4FA2** (`closure_2026_12_04/DR4FA2_near_far_difference_replication/`, result commit after e7048d227b): at matched
  g_N = G M / s^2 (6 bins) and matched absolute magnitude of the fainter star (5 bins), wide pools 2-30 kAU, D_UV =
  **+0.0741 +- 0.0131** (z 5.68; DR4FA1 +0.0734 +- 0.0130). It survives the parallax zero point (Z1 +0.0667; allowed-range top
  +0.0556), matching on apparent magnitude (+0.0579 +- 0.0111) and pipeline equalisations E1-E6 (at most 12 %). Q5 SMOOTH
  TREND: d01 +0.0336 +- 0.0184, d12 +0.0540 +- 0.0163, d23 +0.0296 +- 0.0151, d03 +0.1000 +- 0.0259, step contrast +0.0288 +-
  0.0226. Four-slice levels: 0-150 +0.031 +- 0.014, 150-250 +0.063 +- 0.011, 250-350 +0.111 +- 0.010, 350-500 +0.108 +- 0.009.
  **Nine-slice wide-pool levels: 0-100 +0.015 +- 0.024; 100-150 +0.047 +- 0.018; 150-200 +0.052 +- 0.016; 200-250 +0.072 +-
  0.014; 250-300 +0.092; 300-350 +0.121; 350-400 +0.087; 400-450 +0.116; 450-500 +0.123 (+- 0.014 to 0.017).** The nearest
  slice reads +0.015 +- 0.024. D-FA2-01: on Newton skies the Q5 slice differences scatter 0.84-1.80 times their stated sigmas
  (d03 1.80); D_UV's own sigma is conservative (Newton SD 0.0084 against mean sigma 0.0112). T-TP6: a TP6 boost makes D_UV
  +0.0003 (canonical) / +0.0005 (alt). Sample U 23,524 pairs (< 250 pc), V 27,418 (250-500 pc); wide pools 8,409 / 15,360.
- **DR4TR1** (`closure_2026_12_03/DR4TR1_hidden_triples_forward_model/`): its word NO WORD (twins TW0, TW2, TWm failed as
  frozen, D-TR1-02); rule alone UNDECIDED. Its r_b rows (data | central | HI | LO): U close +0.0377 | +0.0567 | +0.113 |
  +0.034; U mid +0.0545 | +0.0731 | +0.153 | +0.044; V close +0.0606 | +0.0898 | +0.170 | +0.057; V mid +0.1071 | +0.1017 |
  +0.200 | +0.062; clean / top subsets and gamma-hat rows as in its RESULT.md. Derived: combined close +0.046 | +0.069 | +0.135
  | +0.042; combined mid +0.086 | +0.091 | +0.182 | +0.055; combined rise +0.032 | +0.014 | +0.035 | +0.008; **V - U mid +0.053
  +- 0.012 | +0.029 | +0.047 | +0.018**. Companions after selection (central): 12 % of stars (U), 17 % (V). The fraction scale
  dominates its variants (excess x 2.6 over 0.75-1.5); TW2 showed the surviving fraction grows faster than the input. Its
  detector is DR4CS1's H4 (PROVISIONAL; RUWE proxy, ipd screen, resolved-companion triple screen, calibrated on the 250 pc
  field and used for both samples); it leaves out the RUWE a close pair's own partner adds. Population numbers PROVISIONAL,
  from memory. Its second path (gamma-hat) PASSED.
- **DR4ZX1**: R0 = +0.0231 +- 0.0085 (UNDECIDED both footings); TP6 raw rise +0.0257 (canonical) / +0.0307 (alt); free line
  R0_free +0.009 +- 0.010 with c_free 0.40; the remainder sits in V (V +0.042, U +0.002). **DR4SR1**: slight boosts and a
  companion-like rise are NOT SEPARABLE in that sample; BL (bare law, DR4SX1's H2_f via `cs1_mocks.boost_of`) FAR FROM THE
  DATA (chi2 62 / 101) and SEPARABLE from companions. **DR4CP1 / DR5F1**: a true TP6 boost under companions is recovered in 18
  of 100 skies (sigma(R0) about 0.02 against a TP6-size rise of 0.027 / 0.033); companions alone fake it in 2 of 100. Power
  for a slight boost is expected to be low here too.
- **Structure checks run before this file (no velocity statistic, no model-against-data number):** the samples load through
  `fa2_lib.load()`; wide / close (0.3-2 kAU) pair counts by nine-slice: U 0-100 976 / 2,495; 100-150 1,860 / 3,823; 150-200
  2,561 / 4,442; 200-250 3,012 / 4,139; V 250-300 3,252 / 3,423; 300-350 3,247 / 2,708; 350-400 3,242 / 2,091; 400-450 2,972 /
  1,623; 450-500 2,647 / 1,099. Median data distance of the wide pairs per slice 78.7, 127.8, 176.2, 225.0, 275.3, 324.1,
  374.2, 424.8, 474.1 pc. Distance percentiles: U 1 % 39 pc, minimum 8.9 pc. One central companion draw (`tr1_core.full_state`)
  on all pairs takes 0.5-0.7 s and fails the star-level cuts at first draw in 25 % (U) / 23 % (V) of pairs.

## 1. Data, pools, cells, statistic (DR4FA2's, imported read-only)

- `fa2_lib.py` imported read-only: `setup()` (samples, the 64 conditioned Newton skies per sample at P0, check K1 / K2 of
  DR4FA2, wide-pool cells: 6 log g_N x 5 M_abs equal-count edges from the pooled U + V wide pools), `cell_delta`, `combine`,
  `q5_stats`. Per cell: Delta_c = median(statistic vtilde of the cell's pairs, vtilde < 6) / pooled median of the 64 Newton
  skies' values of the same pairs - 1; sigma_c^2 = bootstrap^2 + mock^2; cells need n >= 20.
- **Wide pool** 2-30 kAU (DR4FA2's cells). **Close pool** 0.3-2 kAU at shift 0, cells built the same way from the pooled
  U + V close pools (6 log g_N x 5 M_abs equal-count edges, open outer edges).
- **Slices:** DR4FA2's nine (0-100, 100-150, ..., 450-500 pc), each against its own sample's skies; slice distance x_j = the
  median data distance of the slice's pairs of that pool (non-velocity). **Slice level** l_j = weighted mean over the slice's
  cells (n >= 20) of Delta_c with weights 1 / sigma_c^2 (DR4FA2's level). **Rise** r_j = l_j(wide) - l_j(close), sigma in
  quadrature. Bootstrap keys for the data wide pool are DR4FA2's (`q5_stats(..., "slc9", "Q5n")`), so the data's nine wide
  levels must reproduce DR4FA2's printed values to 1e-4 (check K4; a failure stops the data run).
- **D_UV**: DR4FA2's combine (cells n >= 20 in both samples, w_c = 1 / (sigma_U,c^2 + sigma_V,c^2)).
- None of these statistics depends on the footing (said once here). A footing enters only through a planted template
  (TP6, BL), always per footing and never pooled.

## 2. The companion model pushed through DR4FA2's statistic (main path)

**Mock:** DR4FA2's `sky2` (perspective as recorded, a = 1, b = 0, `pz1_scan.cut_win`, 25 conditioning rounds) with DR4TR1's
companion terms added exactly as `tr1_rb.mock_c` adds them: the companions' mass in the wide orbit's velocity scale (Mt_true +
Mc), each star's photocentre proper motion from the 4-parameter fit (pm1 - pm2) added to the relative proper motion, and the
blend Delta G added to each star's G before masses and vtilde are formed. Conditioning as `tr1_rb.cond_sky`: a pair is kept
when it passes the host cuts **and** neither star fails the star-level companion cuts (RUWE >= 1.4 cut 7, ipd window cut 8,
resolved bright companion cut 13; cut 12 not applied, as in DR4TR1's r_b part); a failing pair redraws orbit, noise, v_r and
both stars' companions. Star response: `tr1_core.star_response`, copied into this lane with three switches (defaults equal the
original bit for bit, check K2). With no companion and no template the mock must equal `fa2_lib.sky2` bit for bit (check K1,
skies 0-3 of each sample with DR4FA2's seeds). Cells are the data pair's (a mock pair inherits its data pair's cell).

**Populations:** DR4TR1's central C, its HI and LO corners (`tr1_corners.json`), and its eight one-at-a-time brackets F_lo,
F_hi, P_lo, P_hi, Q_lo, Q_hi, E_lo, E_hi. **Ablations (information, to say which distance dependence dominates):** NV = RUWE
veto off (cut 7 never fails); NR = no angular resolution (every companion treated as unresolved, ipd and cut-13 screens
off); DF = detector frozen at 150 pc (each star's response computed as if at 150 pc with the same absolute magnitude, the
photocentre proper motion rescaled to the true distance by 150 / d; only the detector's distance dependence is removed).

**Templates (for Q3's calibration):** TP6 = `wbp.gamma_of_y(G M_t / r3^2 / a0_f, ginf_f, wbp.y_extN(a0_f))`, ginf 1.0725
(canonical, a0 9.36e-11) / 1.0900 (alt, a0 1.13e-10), at the mock orbit's true 3-D separation r3 (`cs1_mocks.r3d_of`) as a
velocity factor in the mock (as DR4SX1's `mock_x` applies boosts, before conditioning). BL = `cs1_mocks.boost_of("H2_" + f)`
(DR4SX1's H2_f, DR4SR1's BL), per footing. M_t is the pair's luminous mass (c's M1 + M2).

**Skies** (seed of sky k of family id fid and sample t: `SEED_TD[t] + 1000 fid + k`, SEED_TD = {U: 20261204100, V:
20261204300}; companion stream `default_rng([seed, 500 + fid])`; skies of every family are independent of each other and of
the 64 reference skies):

| family (fid) | skies per sample | use |
|---|---|---|
| C central (0) | 42: k 0-31 prediction and calibration, k 32-41 twins | Q1, Q2, Q3 |
| HI (1), LO (2) | 16 each | Q1, Q2 corners |
| F_lo..E_hi (3-10) | 8 each | variants (information) |
| NV (11), NR (12), DF (13) | 8 each | ablations (information) |
| N Newton, fresh seeds (14) | 26: k 0-15 calibration, 16-25 twins | Q3 calibration, twins |
| TP6c + C (15), TP6a + C (16), BLc + C (17), BLa + C (18) | 26 each: k 0-15 calibration, 16-25 twins | Q3 calibration, twins |

**Model value of a statistic** (slice level, rise, D_UV, slope): the same linear combination as the data's (the data's cell
inclusion and the data's weights) applied to each model sky's cell Deltas (same references); the model value is the mean
over the family's skies, its error SEM = SD over skies / sqrt(R). In the twins (before the data), pseudo-data skies use their
own weights and inclusion, and the "model" is formed with those.

**Diagnostics per slice (central, information):** fraction of stars with a companion after selection, of pairs with at
least one; first-draw failure fractions by cut (7, 8, 13); fraction of surviving companions resolved; median added relative
tangential velocity |pm1 - pm2| x 4.74 d among pairs holding a companion.

## 3. Q1: does the companion model predict the climb?

D_d +- s_d = the data's D_UV (headline statistic); D_m +- SEM_m the model's (data weights); s_c = sqrt(s_d^2 + SEM_m^2);
f = D_m / D_d (error propagated).
- **NO CLIMB TO PREDICT** if D_d / s_d < 2 (existence condition; a sky with no climb earns no word).
- **THE COMPANION MODEL PREDICTS THE CLIMB** if |D_d - D_m| < 2 s_c (D_m / s_c printed beside it; no extra condition, so
  that a model sky read against its own model can reach this word).
- **THE COMPANION MODEL PREDICTS MORE THAN THE CLIMB** if D_m - D_d >= 2 s_c.
- **THE COMPANION MODEL PREDICTS PART OF IT (f = x %)** if D_d - D_m >= 2 s_c, D_m >= 2 SEM_m and f >= 0.15.
- **THE COMPANION MODEL DOES NOT PREDICT IT** otherwise.
The headline word is the central population's; HI and LO get their own words by the same rule (the bracket); the eight
variants and three ablations are printed with D_m and f (information). The same rule applied to the nine-slice slope B (form
L1 of section 5) is printed as information. Slice by slice: data level, model level, difference, z for the wide pool.
**Which distance dependence dominates:** the change of the central model's D_UV and slope under NV, NR, DF (printed, no word).

## 4. Q2: what is left, by distance

For every nine-slice j and for the central population, HI and LO: data minus model for the wide-pool level, the close-pool
level and the rise, with sigma = sqrt(s_data^2 + SEM^2) and z. "Overall" = the weighted mean over the nine slices of each
residual (weights 1 / sigma^2), and the residual of D_UV. Tables only; no word.

## 5. Q3: the zero-distance limit, calibrated

For a sky (data or mock) and a statistic S in {wide level, close level, rise}, with the nine slice values S_j +- sigma_j at
x_j:
- **L1 (primary):** weighted least squares S_j = A + B x_j; the limit is A (d = 0), sigma_A from the fit covariance.
- **L2:** weighted least squares S_j = A' + B' ln(x_j / 100 pc); the limit is A' + B' ln(0.40) (evaluated at d* = 40 pc,
  about U's 1st distance percentile), sigma from the covariance.
- **D (direct, information):** the nearest slice (0-100 pc) value; also the 0-150 pc weighted mean of the two nearest
  slices.

**Calibration.** For each family X in {N, C, TP6c + C, TP6a + C, BLc + C, BLa + C}: mu_X = the mean limit over the family's
calibration skies (C: k 0-31; others k 0-15), SEM_X its error. sigma_eff (per statistic and form) = max(the sky's or data's
own fit sigma, SD of the limit over C's 32 calibration skies). The answer the data are compared with is mu_X, not zero.

**Words per template T in {TP6, BL}, per footing f (statistic wide level, form L1 = the headline; the same rule printed for
L2, D and for the close level and the rise):** sep = (mu_{T+C} - mu_C) / sigma_eff; z_T = (l - mu_{T+C}) / sqrt(sigma_eff^2 +
SEM_{T+C}^2); z_C = (l - mu_C) sign(sep) / sqrt(sigma_eff^2 + SEM_C^2).
- **NOT SEPARABLE (no power)** if |sep| < 3.
- else **ABOVE IT** if z_T sign(sep) >= 2; **BELOW IT** if z_T sign(sep) <= -2;
- else **AT THE ZERO-DISTANCE LIMIT** if z_C >= 2 (the data's limit is within 2 sigma of the template's calibrated limit and
  at least 2 sigma away from the companions-only limit);
- else **NOT SEPARATED (between)**.
- NO WORD where a gating twin fails (section 6).
Also printed for each statistic and form: the data limit; mu_N, mu_C and mu_{T+C} with errors; z against each; the planted
template's shift (mu_{T+C} - mu_C).

**Power, stated before the data (from mock skies only):** for each template, footing, statistic and form: sep; P_AT = fraction
of the 26 T + C skies (calibration and twin) that read AT; P_FA = fraction of the 42 C skies and of the 26 N skies that read
AT; P_BELOW of T + C skies. A comparison with |sep| < 3 carries no word whatever the data say.

## 6. Twins and checks (mock skies only, run and committed before the data run; pass lines fixed here)

- **K1** (stops the lane): the lane's sky function with no companion and no template equals `fa2_lib.sky2` bit for bit on
  skies 0-3 of each sample (DR4FA2 seeds): 4 / 4 each.
- **K2** (stops the lane): the copied star response with default switches equals `tr1_core.star_response` bit for bit on two
  test draws per sample (central population).
- **K3** (stops the lane): the TP6 factor the lane plants equals `fa2_lib.tp6_factor`'s formula at the same y (max difference
  < 1e-12).
- **TW-N** (gates Q1 and Q3): 10 Newton twin skies (N k 16-25) as pseudo-data: (a) Q1 reads NO CLIMB TO PREDICT (against the
  central model) in >= 9 / 10; (b) the wide-level L1 limit is within 2 sigma_eff of mu_N in >= 8 / 10; (c) for every template
  and footing that is separable, the Q3 word is not AT THE ZERO-DISTANCE LIMIT in >= 9 / 10.
- **TW-C** (gates Q1 and Q3): 10 central twin skies (C k 32-41) as pseudo-data, model = C k 0-31: (a) the Q1 word is THE
  COMPANION MODEL PREDICTS THE CLIMB or NO CLIMB TO PREDICT in >= 8 / 10; (b) the wide-level L1 limit within 2 sigma_eff of
  mu_C in >= 8 / 10; (c) for every separable template, not AT in >= 8 / 10.
- **TW-Q1t** (gates Q1): the 10 central twin skies with every pair's vtilde x (1 + 3.56e-4 d / pc) (DR4FA2's trend plant,
  about the data's D_UV on top of the companions'): the word is not PREDICTS THE CLIMB in >= 8 / 10 (power to say "not
  predicted").
- **TW-T** (gates that template's Q3 word, per template and footing): if separable (|sep| >= 3 on the wide L1 limit), the 10
  T + C twin skies read AT in >= 6 / 10; if not separable the twin is not gating (the word is NOT SEPARABLE anyway).
- **Second path** (gates the Q1 word): an independent code path (`td1_second.py`) for the central model's D_UV: its own
  loader arithmetic for s, d, M, M_abs and g_N from the catalogue's raw parallaxes, angles and magnitudes; its own cells
  (np.quantile edges on the wide pools); unconditioned mocks; its own wide orbits (`tr1_second_path.wide_velocity`, Kepler,
  thermal e); its own companion draw and photocentre fit (a copy of `tr1_second_path.inner` with cut 12 removed, as in the
  main path); Gaussian proper-motion noise from each star's errors; per cell D = median(vtilde with companions) /
  median(vtilde without, same orbits and noise) - 1; D_UV with weights 1 / (1 / n_U + 1 / n_V) (data pair counts). 32
  realisations per sample. Compared with the main path's central D_UV computed with the same n-based weights (printed before
  the data). **PASS** if |D2 - D1| <= 0.010 + 0.25 |D1|. If FAIL, Q1 reads NO WORD (second path failed).

## 7. Order, files, compute

1. This file committed alone. 2. `td1_lib.py`, `td1_skies.py`, `td1_twins.py`, `td1_second.py`, `td1_run.py` committed before
any sky is made. 3. `td1_skies.py` (mock skies only; vtilde arrays to `_external_data/dr4td1_work/`), `td1_twins.py` (power,
twins, K checks, n-weighted model D_UV; no data vtilde enters any number) and `td1_second.py` run; outputs committed. 4.
`td1_run.py` run once on the data. 5. `RESULT.md`: words first, a plain-language section, tables, two readings at equal
strength (the excess and its distance trend are ordinary companions and measurement; a distance-independent change of
gravity sits under them), all caveats including every assumption of the companion model that the trend depends on.
Departures only in an append-only `DEPARTURES.md`. At most 3 processes at nice 17.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
