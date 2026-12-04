# DR4FA2 frozen criteria: is DR4FA1's near-far difference D_UV a property of the sky or of the two pipelines?

**Status: FROZEN when this file is committed alone, before any code that forms a Delta.** POST HOC, not blind, information
only. No registered label changes; the registered DR4 wide-binary labels and DR4CS1's word stay UNDECIDED on both footings.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing. No sentence in this lane
may say the data confirm, support, rule out or close anything. Data on disk only; no network.

## 0. What was known before this file (disclosed in full)

- DR4FA1 (`closure_2026_12_04/DR4FA1_faintness_or_acceleration/`): at matched g_N = G M / s^2 (6 bins) and matched absolute
  G magnitude of the fainter star (5 bins), on the 2-30 kAU wide pools of sample U (< 250 pc, 23,524 pairs; wide pool 8,409)
  and sample V (250-500 pc, 27,418 pairs; wide pool 15,360), **D_UV = +0.0734 +- 0.0130 (z 5.64, 30 cells)**; at matched g_N
  only +0.0600 +- 0.0112; at matched absolute magnitude only +0.0769 +- 0.0139; unmatched +0.0539 +- 0.0118. Its word for that
  question: U AND V DIFFER (both footings), power 0.95, Newton twin T-UV-N 10 of 10. Its plants: a TP6 law gives D_UV +0.001;
  its faintness plant B* (vtilde x (1 + 0.0381 per mag of the fainter star above G 13)) gives +0.042. Its per-sample words
  are NO WORD (twins T-N / T-S failed, G0 failed in U). It applied no parallax zero-point correction. At matched apparent
  magnitude, absolute faintness carried no excess inside each sample (U -0.008, V -0.016).
- DR4PZ1 (`closure_2026_12_03/DR4PZ1_parallax_zero_point_propagation/`): DR4 - DR3 parallax offset c1 = -35.23 +- 0.12
  microarcsec, scale s1 = 0.99984 (shift that brings DR4 onto DR3 about +0.035 mas); bin means from -28.6 to -41.5
  microarcsec across G and from -29.0 to -39.4 across bp_rp; allowed range [-0.0045, +0.0764] mas. On its own statistic
  (mid pool, separation bins) the U / V level gap fell by at most 44 % inside the allowed range and closed only at
  +0.205 +- 0.053 mas. Its method (variant A: membership fixed; every DR4 parallax p -> a p + b; d, s, masses, v_perp and
  vtilde recomputed; the Newton skies regenerated with the cuts on the raw parallaxes) is reused here.
- The levels: U +0.042, V +0.087 (DR4UX1 / DR4PZ1 S0 level pools). DR4NF1's word NEAR-FAR GAP NOT EXPLAINED (inside the
  DR4CS1 shell sample, gamma-hat slices 0-500 pc scatter, chi2 16.3 / 10.0 on 5 dof). DR4BF1, DR4ERR1 (DR4 errors
  understated by f about 1.20 overall, 1.09 in the wide pool, the same in U and V; f = 2.99 would be needed to equalise
  V's remainder with U's) and DR4RS1 were read.
- Structure checks run before this file (no Delta, no velocity statistic): DR4PZ1's `sky_pz` regenerates ASX1's stored
  Newton skies bit for bit (4 of 4 per sample checked; 0.05 s per sky); in the wide pools every star carries parallax-pm
  correlations (fraction 1.0 in U and V); share of wide pairs with a measured RV 0.959 (U) / 0.985 (V).

## 1. How U and V and their mocks were built: every difference found (read from code and criteria)

| # | item | U | V | equalisable on disk? |
|---|---|---|---|---|
| P1 | base extract query | parallax > 3.5 | parallax > 1.75; otherwise identical (S/N > 5, error < 2, \|b\| > 10) | superseded by the later cuts (\|b\| > 15, S/N >= 40); nothing to equalise |
| P2 | distance window (cut 3) and mock conditioning window | d < 250 | 250 <= d < 500 | inherent (the question) |
| P3 | parallax consistency \|1000/p1 - 1000/p2\| < min(4 sd, 8 pc): same formula, bites very differently (DR4ERR1: truncation T_i < 3 for 4.3 % of U, 60.9 % of V) | | | yes: E5 (a common cut in z units, data and mock conditioning) |
| P4 | R_chance: builder's stage F on the 250 pc extract | shell stage F (DR4SF1 needed-pairs route, gated equal maths) on the shell extract | the field densities are each extract's own; cannot be recomputed here. Partial: E1 (common stricter thresholds) |
| P5 | cut 13 (triple search, extract fallback) neighbour window | [0, 250) pc | [250, 500) pc | no (neighbour lists not rebuilt here); listed |
| P6 | parallax-pm correlations in mocks (stage G cache) | present for every wide star | present for every wide star | no difference in the wide pool; E3 zeroes them in both (information) |
| P7 | perspective: measured v_r where present, else drawn | 95.9 % measured | 98.5 % measured | yes: E2b (model v_r for every pair in both); E2a (velocity perspective terms off in both mocks, information) |
| P8 | error model: stated covariances, no inflation | same | same | E4: both mocks with all errors x 1.20 (DR4ERR1's measured f); the same factor acts more in V |
| P9 | extinction: none corrected in either (masses from uncorrected G) | smaller dust column | larger | E6: both de-reddened with one fixed model (section 4) |
| P10 | magnitude limit G < 17 both stars, RUWE < 1.4, ipd <= 2, A_V < 0.5, mass 0.464-4.31, RV screen, cut 12 and cut 15 NOT applied | same | same | nothing to equalise; E7 (common RUWE cut) as information |
| P11 | mock seeds | 20261231000 + k | 20261232000 + k | irrelevant |

## 2. Data, pools, statistic (this lane's own code; DR4FA1's matching and D_UV code are not used)

- Loader: DR4PZ1's `pz1_scan.load_sample` / `transformed` / `base_draws` / `sky_pz` (imported, read-only), on
  `sx1_sample_U.csv` and `_external_data/dr4pz1_inputs/asx1_sample_V_copy.csv` (sha256 prefix f1e214a6aaa8221a). Per pair
  at a configuration: s, M = M1 + M2, d, vtilde recomputed by `transformed`; m = the fainter star's apparent G; M_abs =
  m - 5 log10(d / 10); g_N = G M / s^2. Wide pool: 2 <= s < 30 kAU **at shift 0**, membership fixed in every configuration.
- Mocks: 64 conditioned Newton skies per sample per configuration (DR4PZ1 seeds; at configuration P0 they must equal ASX1's
  stored skies: check K1 on all 64 skies, a failure stops the lane).
- **Cells:** a property of the pair, from the (configuration's) data values; a mock pair inherits its data pair's cell
  (DR4FA1 instead put mock pairs in cells by their own mock s; that variant is printed as information). Primary grid: log10
  g_N in 6 equal-count bins and M_abs in 5 equal-count bins, edges from the pooled U + V wide pools at shift 0 (outer edges
  open), kept fixed in every configuration.
- **Per cell and sample:** n = pairs with vtilde < 6. Data median med_d; reference med_ref = the pooled median of all 64
  skies' values (vtilde < 6) of the cell's pairs; Delta_c = med_d / med_ref - 1. sigma_c^2 = sigma_boot^2 + sigma_mock^2:
  sigma_boot = SD of 200 bootstrap medians of the data / med_ref (rng seeded by sample, cell and configuration);
  sigma_mock = SD over skies of (per-sky median / med_ref) / sqrt(64). A twin sky used as data is excluded from its
  reference (63 skies).
- **D_UV** = sum_c w_c (Delta_V,c - Delta_U,c) / sum_c w_c, w_c = 1 / (sigma_U,c^2 + sigma_V,c^2), cells with n >= 20 in both
  samples; sigma = 1 / sqrt(sum w).
- D_UV is a ratio of velocities against Newton skies: it carries no a0 and **does not depend on the footing** (said once
  here). a0 enters only the TP6 twin, which is run per footing.

## 3. Q1: reproduction

**Tolerance fixed now:** **REPRODUCED** if |D1 - 0.0734| <= 0.0130 (one DR4FA1 sigma) **and** D1 / sigma1 >= 2;
otherwise **NOT REPRODUCED**. Information: the same with DR4FA1's mock-cell convention; matched g_N only; matched M_abs only;
unmatched; a finer 10 x 8 grid.

## 4. Q2: pipeline differences equalised (each recomputes D_UV; data unchanged unless said)

- **E1a / E1b** common stricter chance-alignment thresholds: R_chance < 1e-3 and < 1e-4 in both samples (data and their
  mock pairs).
- **E2a** velocity perspective terms off in both samples' mocks (systemic pm and v_r set to zero; information: the data keep
  their real perspective, so this measures how much the modelled perspective term enters D_UV). **E2b** v_r drawn from the
  model for every pair in both samples (equalises the RV share).
- **E3** parallax-pm correlations set to zero in both samples' mocks (information; no coverage difference exists).
- **E4** all three stated errors x 1.20 in both samples' mocks (the cuts keep the stated errors).
- **E5** a common parallax-consistency cut |p1 - p2| / hypot(e1, e2) < 1.5 added to both samples' data and to the mock
  conditioning (DR4PZ1's `cut_win` wrapped, nothing else changed); pairs failing in the data leave both data and mocks.
- **E6** extinction: every star's G de-reddened by A_G = 0.83 A_V,SFD (1 - exp(-d \|sin b\| / 125 pc)) (A_V from each
  extract's `AV_sfd98.npz`); data and mock masses, M_abs and g_N recomputed (cells re-assigned with the shift-0 edges); a
  fixed model, information-grade.
- **E7** (information, not in the word) both samples restricted to ruwe_max <= 1.0127 (DR4BT1's cleanest-third edge).

**Subset guard (E1, E5, E7):** D_UV on 20 random subsets of each sample with the check's kept fractions (seeds 20261204600 +
j); SD_rand = their SD. A subset check can carry or carry part only if D1 - D_X >= 2 SD_rand.

## 5. Q3: parallax zero point (DR4PZ1 variant A in both samples and their mocks)

Configurations: **Z1** a = 1/s1, b = -c1/s1 (DR4PZ1's S1, about +0.035 mas); **Z2** uniform +0.0286; **Z3** uniform +0.0415
(ends of the G-bin means); **Z4** per star by G bin (G < 10: +0.0393; 10-12: +0.0344; 12-14: +0.0415; 14-16: +0.0286; 16-17:
+0.0297 mas); **Z5** per star by bp_rp bin (< 0.8: +0.0385; 0.8-1.2: +0.0394; 1.2-1.8: +0.0379; 1.8-2.5: +0.0310; >= 2.5:
+0.0290); **Z6** -0.0045 and **Z7** +0.0764 (allowed-range ends); **ZS** +0.205 (stress, information, not in the word); grid
0, 0.05, ..., 0.40 mas (information, and the twin). Per-star shifts use this lane's copy of DR4PZ1's mock function with a
per-star b, which must equal `pz1_scan.sky_pz` bit for bit at uniform b (check K2 on 4 skies per sample at b = 0.05; a
failure stops the lane). Cells: shift-0 edges, data values at each configuration.

## 6. Q4: apparent faintness

Overlap range of m: from max(1st percentile U, 1st percentile V) to min(99th percentile U, 99th percentile V) of the wide
pools; pairs outside leave. On the kept pairs: **D_app** at matched g_N (6 bins as above) and matched m (5 equal-count bins
of the pooled kept pairs); **D_abs,sub** at matched g_N and M_abs (primary grid) on the same kept pairs. Kept fractions of
each sample are printed. Both magnitudes matched at once is **not possible**: the distance moduli are disjoint (U < 6.99,
V >= 6.99), so a cell matching m and M_abs holds pairs of one distance modulus; Q5's slices beside 250 pc are the nearest
analogue. The fall is D_abs,sub - D_app.

## 7. Q5: distance slices

Slices 0-150, 150-250, 250-350, 350-500 pc. Delta_j,c per slice and cell (primary grid; each slice against its own sample's
mock skies restricted to the slice's pairs). Adjacent differences d01, d12, d23 and the end-to-end d03, each a weighted mean
over cells with n >= 20 in both slices; step contrast **C = d12 - 0.4 (d01 + d23)** (zero for a trend linear in distance at
the slice centres 75 / 200 / 300 / 425 pc); variances from the per-cell sigmas (cells and slices hold disjoint pairs).
- **STEP AT 250 PC**: d12 / sigma >= 2 and C / sigma_C >= 2.
- **SMOOTH TREND**: d03 / sigma >= 2, C / sigma_C < 2, d01 > 0 and d23 > 0.
- **NOT SEPARATED**: otherwise.
Information: nine slices (0-100, then 50 pc steps to 500) with adjacent differences.

## 8. Twins (mock skies only, run and committed before any data number; pass lines fixed here)

Twin skies 0-9 (U sky k with V sky k), calibration skies 54-63 for expectations.
- **T-N** (gates everything): Newton skies give |D_UV| / sigma < 2 in >= 9 of 10, and the full overall rule (section 9, with
  the checks that can be run on a sky: E1a, E1b, E5's data subset, Q4) gives a word other than NO WORD in <= 1 of 10.
- **T-TP6** per footing (gates everything): vtilde x (1 + (ginf - 1) yE / (yE + y)), y = G M / s_mock^2 / a0_f, ginf 1.0725
  (canonical, a0 9.36e-11) / 1.0900 (alt, a0 1.13e-10), on both samples' skies: |D_UV - e_TP6| / sigma < 2 in >= 9 of 10,
  e_TP6 = mean paired (planted - unplanted) D_UV on skies 54-63, printed.
- **T-APP** (gates Q4): vtilde x (1 + beta max(0, m - 13)) with beta = 0.0666 (B*'s 0.0381 scaled by 0.0734 / 0.042 so that
  it would make a D_UV of the data's size) on both samples' skies: reads "carried by apparent faintness" (D_abs,sub / sigma
  >= 2, D_app / sigma < 2 and D_app <= D_abs,sub / 2) in >= 8 of 10. Power = that fraction.
- **T-PZ** (gates Q3): skies built as DR4PZ1's twin_raw with a planted zero-point error delta = +0.205 mas (raw parallaxes
  low by delta; seeds 20261204950 + k + 10000 x sample index), analysed on the grid against the real sample's references:
  recovered if the zero crossing of D_UV(b) lies within 2 sigma of delta (sigma = sigma_D / \|slope\|, slope fitted within
  +-0.1 mas of the crossing) **and** \|D_UV(delta)\| / sigma < 2, in >= 8 of 10. Power = fraction with D_UV(0) / sigma >= 2.
- **T-Q5** (gates Q5): Newton reads not STEP and not SMOOTH TREND in >= 9 of 10; V skies x 1.073 (a step) read STEP AT 250
  PC in >= 8 of 10; both samples' skies x (1 + 3.56e-4 d / pc) (a linear trend making about the same U-V difference) read
  not STEP in >= 8 of 10 (SMOOTH TREND fraction printed as power).

If a twin fails, the questions it gates read NO WORD; the tables are still printed.

## 9. Words

**Q1**: section 3. **Q5**: section 7.

**Existence condition:** the overall word needs D1 / sigma1 >= 2; otherwise **NO WORD (no difference to carry)**. A sky
with no signal therefore cannot earn a positive word.

For each check X (E1a, E1b, E2b, E4, E5, E6; Z1-Z7; Q4 with D_abs,sub as its baseline in place of D1), fall F_X = D1 - D_X:
- X **carries it** if D_X / sigma_X < 2 and D_X <= D1 / 2 (and, for subset checks, F_X >= 2 SD_rand);
- X **carries part** if not that, F_X >= D1 / 3 (and, for subset checks, F_X >= 2 SD_rand);
- otherwise X does not carry it.
E2a, E3, E7, ZS and the grid are information and never enter the word.

**Overall word** (one of): if T-N or either T-TP6 fails: **NO WORD**. Else, using only checks whose gating twin passed:
1. any check carries it: **CARRIED BY THE PARALLAX ZERO POINT** (a Z check), **CARRIED BY APPARENT FAINTNESS** (Q4),
   **CARRIED BY A PIPELINE DIFFERENCE (named)** (an E check); several are listed together;
2. else any check carries part: **PARTLY CARRIED** (by each such check, its fall in % of the baseline, and D_X +- sigma_X
   with z);
3. else, if every gating twin passed: **THE DIFFERENCE SURVIVES EVERY CHECK**; if a gating twin failed: **NO WORD** (the
   checks that could run are printed).

## 10. Order, files, compute

1. This file committed alone. 2. `fa2_lib.py`, `fa2_twins.py`, `fa2_run.py` committed before any run. 3. `fa2_twins.py`
run once (mock skies only), outputs committed. 4. `fa2_run.py` run once on the data. 5. `RESULT.md` (words first, plain
language, tables, two readings at equal strength: a measurement or contamination effect that grows with distance, and an
effect of how the two samples were built; what a distance-independent boost would and would not explain). Departures only in
an append-only `DEPARTURES.md`. Large intermediates in `_external_data/dr4fa2_work/` (not in git). One process at nice 17.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
