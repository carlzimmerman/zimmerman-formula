# DR4TD2 frozen criteria: the Gaia DR4 wide-binary distance profile and its zero-distance limit at one common cell mix

**Status: FROZEN when this file is committed alone, before any code that forms a level.** POST HOC, not blind, information
only. No registered label changes; the registered DR4 wide-binary labels and DR4CS1's word stay UNDECIDED on both footings.
kappa = 1/2 and 5.41 FITTED. Footings never pooled (canonical a0 9.36e-11; alt 1.13e-10). Rule 6 and P9 stay ADOPTED. Adopts
nothing. No sentence in this lane may say the data confirm, support, rule out or close anything. Data and models on disk only;
no network. Every statistic here is a ratio of velocities against Newton skies and **does not depend on the footing** (said
once here); a footing enters only through a planted template (TP6, BL), always given per footing.

## 0. What was known before this file (disclosed in full)

- **DR4FA2** (`closure_2026_12_04/DR4FA2_near_far_difference_replication/`): wide pools 2-30 kAU; sample U < 250 pc (23,524
  pairs; wide 8,409), V 250-500 pc (27,418; wide 15,360). D_UV at matched g_N = G M / s^2 (6 equal-count bins) x absolute G of
  the fainter star M_abs (5 equal-count bins) = **+0.0741 +- 0.0131** (z 5.68, 30 cells). Q5 SMOOTH TREND: d01 +0.0336 +-
  0.0184, d12 +0.0540 +- 0.0163, d23 +0.0296 +- 0.0151, d03 +0.1000 +- 0.0259 (22 cells), step contrast C = +0.0288 +- 0.0226.
  Nine-slice wide levels **(each slice's own cell mix)**: 0-100 +0.015 +- 0.024; 100-150 +0.047 +- 0.018; 150-200 +0.052 +-
  0.016; 200-250 +0.072 +- 0.014; 250-300 +0.092; 300-350 +0.121; 350-400 +0.087; 400-450 +0.116; 450-500 +0.123 (+- 0.014 to
  0.017). D-FA2-01: on Newton skies the Q5 slice differences scatter 0.84-1.80 x their stated sigmas (d03 1.80); D_UV's own
  sigma is conservative (Newton SD 0.0084 against 0.0112). TP6 makes D_UV +0.0003 / +0.0005.
- **DR4TD1** (`closure_2026_12_04/DR4TD1_distance_trend_and_companion_model/`): companion model (DR4TR1's populations through
  DR4FA2's statistic). Q1 NO WORD (second path failed, 0.0189 against tolerance 0.0180); rule alone PART OF IT, central f 0.44
  +- 0.08 (model D_UV +0.0327 +- 0.0021), HI 0.63, LO 0.34. Wide residual data - model over slices: C -0.004, HI -0.097, LO
  +0.032, F_hi -0.082. Own-mix L1 zero-distance limit of the wide level +0.016 +- 0.014; calibrated mu: Newton -0.003,
  companions C +0.042, TP6 + C +0.072 / +0.079, BL + C +0.147 / +0.154; model L1 with data weights: C +0.046, LO +0.020, F_lo
  +0.021, F_hi +0.091, HI +0.104. Words: TP6 NOT SEPARABLE (no power, sep 2.20 / 2.66), BL BELOW IT (both footings). Data close
  levels +0.001 (0-100), +0.035, +0.043, +0.048, +0.058, +0.054, +0.054, +0.032, +0.034; close L1 slope +0.0075 +- 0.0043 per
  100 pc; wide slope +0.0238 +- 0.0045; rise slope +0.021 +- 0.006. Ablations: DF (detector frozen at 150 pc) removes 84 % of
  the model's D_UV, NR 45 %, NV 20 %. Its mock skies are on disk in `_external_data/dr4td1_work/` (families N 26, C 42, HI 16,
  LO 16, TP6c / TP6a / BLc / BLa + C 26 each, variants 8 each); they are reused here read-only.
- **WBD1 independent review** (`closure_2026_12_04/WBD1_wide_binary_distance_note_DRAFT/REVIEW_INDEPENDENT.md`, read in
  full): only D_UV and d01 / d12 / d23 / d03 are matched cell by cell; the nine-slice levels and the L1 limit are own-mix. Wide
  pool, fainter-star median mass 0.32 Msun at 0-100 pc (81 % below 0.5) to 0.72 at 450-500 (none below 0.5); median total mass
  1.05 to 1.76; median |z| 46 to 263 pc. Close / wide pair count 2.56 to 0.42; close share with theta < 3 arcsec 0.00 to 0.55,
  < 2 arcsec 0.00 to 0.20. Step contrast +0.029 +- 0.023 (about 40 % of D_UV) not excluded. D_UV per g_N bin (low to high,
  reviewer, from DR4FA2's 3-decimal cells): +0.075, +0.088, +0.066, +0.115, +0.061, +0.039 (each +- 0.030-0.034). Parallax S/N
  of the wide pool >= 113 in every slice; mean R_chance 9.4e-4 to 2.5e-4. TP6 + C minus C at L1 +0.030 / +0.037; BL + C minus
  C +0.105 / +0.112 (reviewer estimates).
- **Structure checks run before this file (catalogue columns only; no velocity statistic, no level):** with DR4FA2's 6 x 5
  grid, wide-pool pair counts per cell show that M_abs bin 4 (> 9.50) is empty beyond 350 pc and bins 0-2 (< 8.60) hold 3-17
  pairs per cell at 0-100 pc. Common cells with >= 20 pairs in every slice of a contiguous run (cells / pairs kept per slice):
  0-100 to 450-500: **0 cells**; 0-100 to 300-350: 1 cell; 0-100 to 250-300: 7 cells (728, 1201, 1388, 1179, 686; 21-75 %);
  100-150 to 450-500: 14 cells (395, 620, 958, 1363, 1699, 2024, 2088, 2057; 21-78 %); 150-200 to 450-500: 18 cells. Grid 3
  g_N (pooled tertiles) x M_abs in 0.5 mag bins (edges 5.0 ... 10.0, open ends): 100-500 12 cells (19-58 %), 0-100 to 450-500
  0 cells. The same grid with total mass in 2 bins (pooled median): 150-500 21 cells (26-63 %), 100-500 8 cells (11-31 %).
  Closest angular separation in the catalogues: wide pool >= 4.0 arcsec in every slice (minimum 4.01 at 450-500); close pool
  (0.3-2 kAU) minimum 3.11 arcsec at 0-100 pc and 0.83-1.21 arcsec beyond 200 pc; close share below 3 / 4 arcsec per slice
  0.00 / 0.04 (0-100) rising to 0.55 / 0.92 (450-500). Fainter-star median mass per slice 0.32, 0.38, 0.42, 0.47, 0.53, 0.57,
  0.62, 0.66, 0.72 Msun (wide); 0.31 to 0.68 (close). **So the nearest slice (0-100 pc) shares no populated cell with the
  farthest (450-500 pc) on any grid tried; a matched profile can exist only over the range where the mixes overlap.**

## 1. Data, pools, references (imported read-only)

`fa2_lib.setup()` (samples, the 64 conditioned Newton reference skies per sample at P0, checks K1 / K2) and DR4TD1's
`td1_lib` (companion sky function, close-pool cells, saved skies) are imported read-only. Wide pool 2-30 kAU and close pool
0.3-2 kAU at shift 0. Slices: DR4FA2's nine (0-100, 100-150, ..., 450-500 pc), each pair in its own sample (U below 250 pc, V
above), each slice against its own sample's 64 reference skies. Per cell c and slice j: Delta_{j,c} = median(vtilde < 6 of the
cell's pairs) / pooled median of the 64 reference skies' values of the same pairs - 1; sigma_{j,c}^2 = bootstrap^2 (200
draws) + mock^2, exactly DR4FA2's `cell_delta` (bootstrap keys prefixed "TD2").

## 2. Q1: the profile at one common cell mix

**Grids (edges from the pooled U + V pool at shift 0, open outer edges):**
- **Primary P:** DR4FA2's grid, 6 log g_N x 5 M_abs equal-count bins (wide pool).
- **Variant A (information):** 3 log g_N equal-count bins x M_abs in 0.5 mag bins (edges 5.0, 5.5, ..., 10.0, open ends).
- **Variant M (information; total mass added):** variant A x total mass M = M1 + M2 in 2 equal-count bins.

**Common cells and matched range (fixed from pair counts, non-velocity, identical for data and every mock sky):** for a
contiguous run of slices, the common cells are those holding >= 20 pairs (all pairs, before the vtilde cap) in every slice of
the run. The **matched range** is the longest run whose common set has >= 4 cells and keeps >= 15 % of the pool's pairs in every
slice of the run; ties go to the run keeping more pairs. The **near run** is the longest run that starts at 0-100 pc under the
same rule (information, words printed beside the headline, labelled near run). Slices outside the matched range are listed as
"cannot be included" with the reason (no common cells / keeps < 15 %).

**Common distribution:** p_c = (pairs of cell c summed over the run's slices) / (the same over all common cells). Matched level
l_j = sum_c p_c Delta_{j,c}; sigma_j^2 = sum_c p_c^2 sigma_{j,c}^2. A cell whose Delta is undefined in a slice (< 2 pairs below
the cap) is dropped from that slice and p renormalised (not expected; counted and printed). Slice distance x_j = median distance
of the slice's kept pairs. Printed per slice: pairs in the pool, pairs kept, fraction, l_j +- sigma_j, and the fainter-star
median mass of the kept pairs (to show the matching). **Covariance between slices:** analytic zero (disjoint pairs, independent
bootstrap and mock terms); the empirical covariance and correlation of the matched levels over the 16 Newton calibration skies
(section 7) are printed.

**Statistic and word (matched range, primary grid):** B = WLS slope of l_j on x_j (per 100 pc); sigma_B,eff = max(the fit's
sigma_B, SD of B over the 16 Newton calibration skies). B_ref = mean B over the 10 trend-plant twin skies (section 7, T-TR),
fixed before the data.
- **THE MATCHED PROFILE RISES** if B / sigma_B,eff >= 2;
- **THE MATCHED PROFILE IS FLAT** if |B| / sigma_B,eff < 2 and B + 2 sigma_B,eff < 0.5 B_ref;
- **NOT DECIDABLE** otherwise, or if the range holds fewer than 3 slices, or if the power twin T-TR fails (no power).
- **NO WORD** if a gating twin (T-N, T-B, T-MIX) or the second path fails.
The word names the range (e.g. "over 100-500 pc"). Also printed: matched end-to-end difference (last minus first slice of the
range), each adjacent matched difference, and the companion model's matched profile (C, HI, LO, mean over calibration skies;
information).

## 3. Q2: the zero-distance limit on the matched profile

Forms on the matched levels (primary grid, matched range): **L1** (headline) WLS l_j = A + B x_j, limit A; **L2** WLS l_j = A' +
B' ln(x_j / 100 pc), limit at 40 pc; **D** the nearest matched slice's level. The same three forms on the near run (information,
words printed labelled near run).

**Calibration (mock skies treated identically: same common cells, p_c, cap, bootstrap, fit):** mu_X = mean limit over the
calibration skies of family X, SEM_X = SD / sqrt(R).
- companions-only, population P in {none (Newton N), C, HI, LO}: N k 0-15 (DR4TD1), C k 0-31 (DR4TD1), HI k 0-15 and LO k 0-15
  (DR4TD1);
- template T in {TP6c, TP6a, BLc, BLa} plus population P: T + C k 0-15 (DR4TD1); **new here** T + none, T + HI, T + LO, 26
  skies each (k 0-15 calibration, 16-25 twins); **new** companions-only twins HIt and LOt, 10 skies each. New skies use
  DR4TD1's sky function (`td1_lib.sky_cx`, templates TP6 = `wbp.gamma_of_y` at the true 3-D separation, ginf 1.0725 / 1.0900,
  and BL = `cs1_mocks.boost_of("H2_" + footing)`), seeds SEED_TD2 = {U: 20261204650, V: 20261204850} + 1000 fid + k (fid per
  new family, listed in the code; disjoint from DR4TD1's and the reference skies' seeds), companion stream
  `default_rng([seed, 600 + fid])`.

**Word per template T, footing f and population P** (DR4TD1's rule, `td1_lib.q3_word`): sigma_eff = max(the data's fit sigma,
SD of the limit over P's calibration skies); sep = (mu_{T+P} - mu_P) / sigma_eff; NOT SEPARABLE (no power) if |sep| < 3; else
ABOVE IT / BELOW IT if z_T sign(sep) >= 2 / <= -2; else AT THE ZERO-DISTANCE LIMIT if z_P >= 2; else NOT SEPARATED (between).
**Combined word for T and f:** the common word if all four populations (none, C, HI, LO) give the same word; otherwise
**DEPENDS ON THE COMPANION POPULATION**, with the table. NO WORD for (T, f) if any of its gating twins fails (section 7: T-N
and the population twins T-P; T-T per population where separable) or if the second path fails for L1.

## 4. Q3: the step at 250 pc (one common cell mix)

On the primary grid's matched range (common mix): WLS fit l_j = A + B x_j + S [slice in V]; **S** is the step, sigma_S from the
fit; sigma_S,eff = max(sigma_S, SD of S over the 16 Newton calibration skies). Printed: the boundary difference l(250-300) -
l(200-250), every adjacent difference inside U and inside V and their weighted mean, the local contrast C4 = d_boundary - 0.5
(d_below + d_above) with its sigma, S in the statistic's units and as a fraction of the data's D_UV (this lane's recomputation,
which must equal DR4FA2's +0.0741 to 1e-4, check K4). Power: fraction of the 10 step-plant twins (V skies x 1.037, half of D_UV)
reading A STEP IS SEEN; the full-size step (x 1.074) printed.
- **A STEP IS SEEN** if |S| / sigma_S,eff >= 2 (sign printed);
- **NO STEP SEEN** if |S| / sigma_S,eff < 2 **and** the half-D_UV power >= 0.8; the bound printed is S +- 2 sigma_S,eff and
  |S| + 2 sigma_S,eff as a fraction of D_UV;
- **NOT DECIDABLE** if |S| / sigma_S,eff < 2 and the power < 0.8 (the same bound printed);
- **NO WORD** if a gating twin (T-N, T-TR, T-B, T-MIX: each A STEP IS SEEN in <= 1 of 10) or the second path fails.
If the matched range does not hold at least 2 slices on each side of 250 pc, Q3 reads NOT DECIDABLE (no common mix across the
boundary).

## 5. Q4: D_UV against acceleration

DR4FA2's primary grid and combine; for each g_N bin i (0 lowest .. 5), D_i = weighted mean of (Delta_V - Delta_U) over that
bin's five M_abs cells with >= 20 pairs (vtilde-capped count, DR4FA2's rule) in both samples. Low = bins 0-2 combined, high =
bins 3-5 combined; Delta_LH = D_low - D_high. Every sigma used in a word is sigma_eff = max(own sigma, SD over the 16 Newton
calibration skies). Existence: overall D_UV / sigma >= 2, else NOT DECIDABLE (no difference).
- **ONLY AT LOW ACCELERATION** if Delta_LH / sigma_eff >= 2 and D_high / sigma_eff < 2;
- **SAME AT EVERY ACCELERATION** if |Delta_LH| / sigma_eff < 2, D_low / sigma_eff >= 2, D_high / sigma_eff >= 2 and the chi2
  of the six D_i about their weighted mean (sigma_eff per bin, 5 dof) has p >= 0.01;
- **NOT DECIDABLE** otherwise; **NO WORD** if a gating twin fails (T-N reads either positive word in <= 1 of 10; T-TR reads
  ONLY AT LOW in <= 1 of 10; T-LOW reads SAME in <= 1 of 10).
Predictions printed from mock skies (mean D_i per bin): Newton; a distance-independent boost (TP6 per footing, and a uniform x
1.05); the trend plant (a distance-dependent contaminant acting at every acceleration); the low-only plant; the companion model
C, HI, LO (DR4TD1 skies; a distance-dependent contaminant of the model's kind). Power: P(SAME | T-TR), P(ONLY LOW | T-LOW).

## 6. Q5: the close pool on equal terms

**Angular floor, fixed now from the catalogues' resolution: theta >= 3.0 arcsec** in every slice (pair property; data and its
mocks). Reason: the record's detector model resolves companions from 1.2 arcsec (H4 RHO_RES) and the ipd window ends there;
Gaia's BP / RP windows are 3.5 x 2.1 arcsec, so blended photometry (hence the masses) acts below about 2-3.5 arcsec; the wide
pool is at >= 4.0 arcsec everywhere; the close pool's closest pairs reach 0.83 arcsec beyond 200 pc. 3.0 arcsec keeps 45 % of
the 450-500 pc close pool. Information: floors 2.0 and 4.0 arcsec. Close cells: DR4TD1's close grid (6 log g_N x 5 M_abs from
the pooled close pools, no floor); common cells and matched range by section 2's rule on the floored close pool.
- Close matched slope B_close (as Q1, sigma_eff from the Newton calibration skies; B_ref,close from T-TR on the close pool):
  **CLOSE POOL CLIMBS** if B_close / sigma_eff >= 2; **DOES NOT CLIMB** if |B_close| / sigma_eff < 2 and B_close + 2 sigma_eff
  < 0.5 B_ref,close; **NOT DECIDABLE** otherwise (also if the range has < 3 slices or T-TR's close power < 0.8).
- Rise r_j = l_j(wide, primary matched) - l_j(close, floored matched) on the slices in both ranges, sigma in quadrature;
  slope B_rise with sigma_eff from the Newton skies; B_ref,rise from the trend planted on wide pairs only (T-TRW): **THE RISE
  CLIMBS** / **THE RISE DOES NOT CLIMB** / **NOT DECIDABLE** by the same thresholds.
- NO WORD if T-N (CLIMBS in <= 1 of 10 for close and for rise) or T-MIX (not CLIMBS in >= 9 of 10) fails.

## 7. Twins, power and the second path (mock skies only; run and committed before any data number)

Newton pseudo-data: DR4TD1's N family, k 0-15 calibration (SDs, mu_N), k 16-25 twins, analysed against the 64 reference skies.
Plants multiply a twin sky's vtilde (every pair, wide and close, unless said):
- **T-N** Newton twins. Gates Q1 (RISES in <= 1 of 10), Q3, Q4, Q5 as listed; Q2: the matched L1 limit within 2 sigma_eff of
  mu_N in >= 8 of 10 and, for every separable template, not AT in >= 9 of 10.
- **T-TR** trend x (1 + 3.56e-4 d / pc) (DR4FA2's plant). Power for Q1: RISES in >= 8 of 10 (else Q1 NOT DECIDABLE, no power);
  B_ref = its mean B. Q3: A STEP in <= 1 of 10. Q4: ONLY AT LOW in <= 1 of 10; P(SAME) printed. Q5: close power and B_ref,close.
- **T-TRW** trend on wide pairs only: B_ref,rise and the rise power (information).
- **T-B** distance-independent boost: TP6 per footing (`fa2_lib.tp6_factor` at the twin's own mock s and the pair's luminous
  mass) and a uniform x 1.05. Each gates Q1 (not RISES in >= 9 of 10) and Q3 (A STEP in <= 1 of 10).
- **T-STEP** V skies x 1.037 (half of D_UV) and x 1.074 (information): Q3 power; Q1 reading printed.
- **T-MIX** a mix-only effect: x (1 + 0.25 max(0, M_f - 0.30)), M_f = the fainter star's catalogue mass (no distance in it).
  Gates Q1 and Q5 (not RISES / not CLIMBS in >= 9 of 10) and Q3 (A STEP in <= 1 of 10). Printed: its own-mix nine-slice slope
  (DR4FA2 style), to show it would mimic a rise there, and the fraction reading IS FLAT.
- **T-LOW** distance-dependent effect at low acceleration only: x (1 + 7.12e-4 d / pc) for wide pairs in g_N bins 0-2 of the
  primary grid. Gates Q4 (SAME in <= 1 of 10); P(ONLY LOW) printed.
- **T-P / T-T** (Q2): companions-only twins C k 32-41, HIt, LOt and Newton k 16-25: not AT in >= 8 of 10 (Newton >= 9 of 10)
  for every separable template; T + P twins (k 16-25): AT in >= 6 of 10 where separable (not gating where not separable).
- Companions only (C k 32-41, HIt, LOt): their Q1-Q5 readings printed (what the companion model makes of the matched profile).
- Reachability, printed: fraction of Newton twins reading IS FLAT / NO STEP SEEN / DOES NOT CLIMB.

**Second path (`td2_second.py`, gates Q1, Q2 L1 and Q3):** an independent implementation of the matched level, slope, L1 limit
and step: its own SI arithmetic for d, s, M, M_abs, g_N and the data's vtilde from the catalogue's raw parallaxes, angles,
proper-motion differences and magnitudes (with the builder's mass-luminosity relation); the reference medians from ASX1's
stored Newton skies (float32 files, not the regenerated ones); its own cell assignment (np.digitize on its own np.percentile
edges); its own per-cell sigma (median error 1.2533 x SD / sqrt(n) of the data plus the SD of the 64 per-sky medians / 8);
its own fits (np.polyfit with weights). On the 16 Newton and 32 central calibration skies both paths compute B, the L1 limit and
S; **tolerance per statistic = |mean(path 2 - path 1)| + 3 SD(path 2 - path 1)** over those 48 skies (printed before the data).
On the data: PASS if |path 2 - path 1| <= tolerance; a FAIL turns the question it gates to NO WORD.

**Checks that stop the lane:** K1 / K2 of DR4FA2 (in `setup`); K3: the lane's new-family sky function with no companion and no
template equals `fa2_lib.sky2` bit for bit on skies 0-3 of each sample; K4 (data run): this lane's D_UV equals DR4FA2's to 1e-4.

## 8. Order, files, compute

1. This file committed alone. 2. `td2_lib.py`, `td2_skies.py`, `td2_twins.py`, `td2_second.py`, `td2_run.py` committed before
any sky is made. 3. `td2_skies.py` (new families; parts and arrays in `_external_data/dr4td2_work/`), then `td2_twins.py`
(calibration, power, twins, second-path tolerance; no data vtilde enters any number); outputs committed. 4. `td2_run.py` run
once on the data. 5. `RESULT.md`: words first; a plain-language section saying what changed against DR4FA2 and DR4TD1 and what
did not; tables; two readings at equal strength (ordinary companions and measurement under Newtonian gravity; a
distance-independent change of gravity under a distance-dependent contaminant); all caveats. Departures only in an append-only
`DEPARTURES.md`. At most 3 processes at nice 17.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
