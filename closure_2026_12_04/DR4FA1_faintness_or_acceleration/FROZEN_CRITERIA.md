# DR4FA1 frozen criteria: does the faint-companion excess follow the fainter star's magnitude or the pair's acceleration? (POST HOC)

Frozen 2026-12-04, before any script of this lane was written and before any number of this lane was formed.
**POST HOC, not blind, information only, no weight for any registered label in either direction.** The registered DR4
wide-binary labels (UNDECIDED on both footings) and DR4CS1's registered word (UNDECIDED) are untouched. kappa = 1/2 and 5.41
FITTED. Canonical (a0 = 9.36e-11 m/s^2, from the dark-energy density) and alt (a0 = 1.13e-10 m/s^2, from the total density)
footings are never pooled. **Matching on g_N = G M / s^2 does not depend on the footing** (a0 only rescales the g_N axis; the
cells are quantiles); a0 enters only the planted law templates, so every word is given per footing. Rule 6 and P9 stay
ADOPTED. Nothing is adopted. No sentence of this lane says data confirm, support, rule out or close anything; the
contamination reading and the acceleration-scale reading are given at equal strength. Lane id checked free
(`ls closure_2026_12_0*/ | grep -i FA1` and `git log --oneline -40 | grep -i FA1` returned nothing).

## The question

DR4RS1's feature table: at matched separation (14 sub-bins of 2-30 kAU), pairs whose fainter star is fainter (high half of
apparent G of the fainter star) carry more excess: V +0.0836 +- 0.0134 (z 6.23), U +0.0544 +- 0.0172 (z 3.16). Two readings:
(A) acceleration: a fainter companion at fixed s means a lighter pair and a lower g_N, and the excess is a function of g_N;
(B) faintness: the excess follows the fainter star's magnitude whatever the acceleration (astrometry, hidden companions). A
third scale is carried alongside: the companion-like velocity scale G M / s. Second question: at matched g_N and matched
absolute magnitude of the fainter star, do U (< 250 pc) and V (250-500 pc) agree?

## 0. Disclosure: what was seen before freezing (this lane is NOT blind)

- DR4RS1 in full (criteria, RESULT, rs1_run.py, rs1_results.json). The G_faint row above, its thirds (U +0.070 +- 0.021,
  V +0.102 +- 0.017), the parallax-error twin row (U +0.054, V +0.078; Spearman +0.92 with G_faint within sub-bins), and the
  mock skies' own high - low on that row (U +0.005, V +0.015, already subtracted in Delta). All other rows of that table.
- DR4KN1 in full: five total-mass classes x twelve separation bins; NO WORD (twins TW-N, TW-X failed), rule alone NO POWER;
  p-hat +1.38 +- 0.70; per-sky errors from its chi2 profile about two times too small (D-KN1-03); template exponents in its
  estimator (TP6 canonical +0.12, alt +0.85, sky SD about 1.1). **Lessons used here:** (i) the mass lever at fixed s is
  short (0.43 dex in median log M), so g_N against s or against G M / s cannot be separated well; this lane does not ask
  that question for a word (it is printed as information); (ii) errors are checked against Newton skies (section 6, E1)
  before any word; (iii) each twin is defined by the same rule the data use, with expectations measured on separate skies.
- WMC1 (mass calibration): AST1's low-minus-high mass half at fixed s (+0.061 +- 0.018 in a 7,416-pair sample) disappears
  when DR4's own dynamical-mass offset per M_G is put in (NO WORD: twins failed); the catalogue relation is too high for
  M_G 3-7 and too low above M_G about 8 (one 14-point bin, extrapolated over 61.5 % of pairs). **This is a third reading of
  the faint row (a mass-calibration error is a function of absolute magnitude, and is distance-independent). It is not
  represented in the mocks (below) and is carried in the readings and caveats; no plant of it is made.**
- DR4BF1 (r_b excess 2-30 kAU grows toward faint thirds in both samples; against absolute magnitude the six groups line up
  better than against apparent; no significant slope; its faint-only twin failed), DR4CT1 (G_faint carries the excess
  better than angle or separation; NO WORD), DR4NF1 (near-far gap NOT EXPLAINED), DR4ZX1 (definitions; R0 U +0.0016 +-
  0.0110, V +0.0422 +- 0.0114), DR4CS1's mock code (each mock pair is drawn at its real pair's catalogue masses, magnitudes,
  distance, position and error covariance).
- Read for structure only (no velocity statistic formed): `asx1_skies_[UV].npz` keys and shapes (H0_s, H0_v and T_canonical,
  T_alt, H2_*, COMP, H0_flat, H0_f1.3, each 64 x N). Two checks of mock columns against catalogue columns, no velocity
  statistic: the U Newton sky 0 mock s over the real s has percentiles 1 / 50 / 99 % = 0.991 / 1.000 / 1.009 (mock s tracks
  the real s); 92 % of V's T_canonical mock s equal H0_s (the boosted skies are partly re-drawn by conditioning). The record's
  T_* skies carry gamma_inf 1.1375 / 1.1575 (the 250 pc gamma-hat), **not** TP6 (1.0725 / 1.0900), so they are not used as
  the TP6 plant.
- `wide_binary_pipeline.py`: gamma_of_y(y, ginf, yE) = 1 + (ginf - 1) yE / (yE + y), y_extN(a0) from GEXT_PHYS = 1.9 x
  9.36e-11; mass_of_MG (Banik+2024 eq. 6 cubic); VTCAP = 6.

## 1. Inputs and per-pair variables (no network; read-only outside this folder)

Exactly DR4RS1's loading (its `load()` and `star_cols()` imported, unchanged): samples U and V, vtilde, masses, distance,
stars' G from each extract's stage_A.npz; the 64 conditioned Newton + noise + perspective skies per sample (`H0_s`,
`H0_v` of `asx1_skies_[UV].npz`); `modmed` from the extended thermal model. **Pool: DR4RS1's wide pool** (0.3-30 kAU lab0
pairs with 2 <= s < 30 kAU, real s; U 8,409, V 15,360), both rung halves, r_b on vtilde < VTCAP.

Per pair: s (kAU); M = M1 + M2 (catalogue pipeline masses: Banik+2024 eq. 6 cubic of each star's absolute G at the
catalogue distance); **g_N = G M / s^2**; **v2 = G M / s** (companion-like velocity scale); **m = apparent G of the fainter
star**; **M_abs = m - 5 log10(d / 10 pc)** (catalogue d; no extinction term).

**Mass error.** Distance (parallax S/N >= 40: <= 2.5 %, about 1 % in M), the relation's intrinsic scatter (the record's
mock error model uses 5.5 % per star), and the WMC1 systematic (above). g_N error about 0.03-0.05 dex, against g_N cells
about 0.2 dex wide.

**Representation in the mocks.** Each mock pair is drawn at its real pair's catalogue masses (its true orbit mass),
magnitudes, distance and errors; its s is its own mock s (tracks the real s to 1 %). So: s FULL (mock s); M FULL as the orbit
mass, **its error NOT represented** (the mock's true mass equals the catalogue mass; the mass-luminosity relation is exact in
the mocks); g_N and v2 FULL (catalogue M, mock s); m FULL; M_abs FULL (catalogue d; the mock's own distance draw is not
stored). Every row below therefore enters with mocks that carry mass and magnitudes; the unrepresented mass error is a
caveat on every g_N and v2 row, not a descriptive-only flag. **Apparent m is primary** (reading B is astrometric, and DR4RS1's
row is apparent); M_abs rows are a variant (information, no word).

Cells use the data's values for real pairs and the mock's own value (mock s, catalogue M) for mock pairs. Group labels
(halves) are the real pair's, inherited by its mock pair (DR4RS1's convention).

## 2. Statistics (fixed)

- **Cell r_b and Delta.** r_b(cell, group) = median(vtilde < VTCAP) / norm_c - 1; Delta = r_b(data) - mean over the 64
  skies of r_b(mock, same labels); sigma^2 = bootstrap^2 (200 resamples, seeded) + SD_skies^2 / 64. norm_c = the mean over
  the 64 skies of the median mock vtilde of all pool pairs in the cell (for F_s: DR4RS1's modmed of the parent bin).
- **Matched difference of halves:** inside each matching cell the pool is split at the median of the split variable (by
  rank, ties by pair order); d_c = Delta(c, half 1) - Delta(c, half 0); combined with common weights
  w_c = 1 / (sigma_1,c^2 + sigma_0,c^2) over cells with >= 5 pairs in each half; error 1 / sqrt(sum w_c). The mocks enter
  through Delta, so they get the same selection and weights.
- **Matching cells:** 14 equal-count quantile bins of the matching variable over the sample's data wide pool (for F_s:
  DR4RS1's 14 separation sub-bins).
- **Rows (per sample):**
  - **F_s** = faint - bright (m halves) at matched s (DR4RS1's row, reproduced; gate G0).
  - **C1 (headline)** = faint - bright (m halves) at matched log g_N.
  - **G_m** = low g_N - high g_N half at matched m (positive under A).
  - **C1v** = faint - bright (m) at matched log v2; **V_m** = low v2 - high v2 at matched m.
  - **S_m** (information) = wide - narrow s half at matched m.
  - Absolute variant (information): **C1a** = faint - bright (M_abs halves) at matched log g_N; **G_ma** = low - high g_N at
    matched M_abs; **AmA** = faint - bright apparent at matched M_abs; **AaM** = faint - bright absolute at matched m.
- **Second question:** 2-D cells = 6 log g_N bins x 5 M_abs bins (equal-count quantile edges of the pooled U + V wide pools;
  labels only). Delta per cell per sample (each against its own 64 skies). **D_UV = sum w (Delta_V - Delta_U) / sum w**,
  w = 1 / (sigma_U^2 + sigma_V^2), cells with >= 20 pairs in each sample. Information: D_UV at matched g_N only (6 bins),
  matched M_abs only (5 bins), and unmatched (whole pool).

## 3. Planted skies (mock skies only; sky roles fixed)

Sky roles: **twins 0-9, power 10-29, calibration 54-63.** A sky used as data is referenced to the other 63 Newton skies
(leave one out); its errors are its own bootstrap plus SD^2 / 63. Plants multiply the mock pair's vtilde.
- **TP6_f (record-size law, per footing):** vtilde x gamma_of_y(G M / s_mock^2 / a0_f, ginf_f, y_extN(a0_f)), ginf 1.0725
  (canonical) / 1.0900 (alt), at the projected mock separation (not DR4SR1's 3-D per-pair gamma; not re-conditioned).
- **A*_f (acceleration reading of the row, per footing):** the same shape with ginf - 1 scaled so that the mean paired
  (planted minus unplanted, same sky) F_s over V's calibration skies equals +0.0836. Found by three proportional steps from
  ginf - 1 = 0.5, capped at 3.0 (if the cap binds, printed). The same law is applied to U. Its amplitude is printed;
  a large value means a g_N law of TP6's shape must be large to make the row.
- **B* (faintness reading):** vtilde x (1 + beta max(0, m - 13)), beta scaled the same way on V's calibration skies to a
  paired F_s of +0.0836 (from beta = 0.03); the same function applied to U.
- **Expectations (calibration skies, paired means):** for every row X and plant P, e_P(X) = mean over skies 54-63 of
  [X(planted sky) - X(same sky unplanted)]. In particular **k_A,f = e_A*f(C1)**, **k_B = e_B*(C1)**, **g_B = e_B*(G_m)**,
  **a_G,f = e_TP6f(G_m)**, **b_UV = e_B*(D_UV)** (U sky k with V sky k). The share of the row a record-size law makes,
  e_TP6f(F_s) / 0.0836, is printed.
- **Information plant:** the record's COMP skies (DR4SX1's fixed added velocity, 0.10 km/s per axis on a random half) as data
  against H0: C1, C1v, G_m, V_m printed (what an added velocity does in these rows). No word.

## 4. Decision statistics and power (stated before the run; computed on mock skies only)

For a set (data or sky): **zF = (C1 - k_A,f) / sigma_C1** (does the row survive matching on g_N beyond what a pure g_N law
leaves); **zB = (k_B - C1) / sigma_C1** (is it smaller than the faintness reading predicts); **zG = (G_m - g_B) /
sigma_G** (does g_N carry excess at matched faintness). After E1 (section 6) every sigma is multiplied by the E1 factor.
- **Power of C1 (per footing):** min(P_A, P_B), P_A = fraction of A*_f power skies with zB >= 2, P_B = fraction of B*
  power skies with zF >= 2 (TP6 at record size makes almost no row, so for C1 the A side uses A*_f; TP6's C1 and F_s are
  printed).
- **Power of G_m (per footing):** min(fraction of TP6_f power skies with zG >= 2, fraction of B* power skies with
  (a_G,f - G_m) / sigma_G >= 2).
- **Power of D_UV (per footing):** min(fraction of B* power sky pairs with |D_UV| / sigma >= 2, fraction of TP6_f power sky
  pairs with |D_UV - b_UV| / sigma >= 2).
- Also printed: the same powers with A*_f in place of TP6_f, and for the v2 rows (C1v, V_m) and absolute variants, the
  plant expectations (no power rule, no word).
- **A comparison with power < 0.80 carries no word** (section 7).

## 5. Twins (pass lines fixed now; skies 0-9; per sample, per footing where a0 enters)

- **T-A:** A*_f planted sky reads **ACCELERATION CARRIES IT** (section 7 rule, steps 2-3) in >= 8 of 10.
- **T-B:** B* planted sky reads **FAINTNESS CARRIES IT** in >= 8 of 10.
- **T-N:** Newton sky reads neither (not ACCELERATION, not FAINTNESS, not BOTH) in >= 9 of 10.
- **T-S (mass scramble):** on each A*_f sky (planted with the true masses), masses are shuffled among the pairs of the same
  one of 28 fine separation bins (each DR4RS1 sub-bin halved in log s; seeded) for the cells and labels of data and reference
  skies alike. Acceleration signal = **Red = F_s - C1** (how much of the row matching on g_N removes); its sigma = SD of Red
  over Newton skies 0-29 as data. Pass: Red / sigma >= 2 with true masses in >= 8 of 10 AND |Red_scrambled| / sigma < 2 in
  >= 8 of 10.
- **T-UV-N:** Newton sky pairs (U sky k, V sky k, k = 0-9) give |D_UV| / sigma < 2 in >= 9 of 10.

A failed twin makes that sample's word (and footing's, where a0 enters) **NO WORD**; all tables are still reported.

## 6. Gates and checks

- **G0:** F_s reproduces DR4RS1's G_faint row within 0.001 in value and 10 % in sigma, per sample. Fail -> departure, NO WORD.
- **E1 (errors against Newton skies):** SD of z(C1) and of z(G_m) over Newton skies 0-29 as data. If either SD exceeds 1.30,
  every sigma of that sample is multiplied by the larger SD for the decision statistics (data, twins and power alike).
- **Second path (`fa1_check.py`, separate code, none of the first path's cell functions):** C1 by inverse-probability
  weights in 28 fine log g_N bins (equal-count quantiles of the data pool): w_i = N_pool,k / N_half,k; vtilde divided by the
  mean over skies of its fine bin's median mock vtilde; one weighted median per half over the pool, the same per-pair
  weights on each mock sky (mock pairs in their mock fine bin); C1_2 = [wmed(data faint) - mean wmed(mock faint)] - [same,
  bright]; error from 200 weighted bootstraps plus SD_skies / 8. **Agreement:** |C1 - C1_2| <= 1.0 sigma(C1), and the same
  sign when either is >= 2 sigma. Fail -> NO WORD for that sample.

## 7. Words

**Per sample (U, V never pooled) and per footing:**
1. **NO WORD** if G0 fails, the second path disagrees, or T-A_f, T-B, T-N or T-S_f fails.
2. **NOT SEPARATED (no power)** if the power of C1 < 0.80.
3. With zF, zB, zG (section 4); the G arm is usable if the power of G_m >= 0.80 (else "(second arm without power)" is added
   and the zG conditions are dropped):
   - **FAINTNESS CARRIES IT:** zF >= 2, zB < 2 and zG < 2;
   - **ACCELERATION CARRIES IT:** zF < 2, zB >= 2 and zG >= 2;
   - **BOTH CARRY PART:** zF >= 2 and (zB >= 2 or zG >= 2);
   - otherwise **NOT SEPARATED** (neither reading's C1 is excluded, or the arms disagree).

**Second question (per footing; a0 enters only the power):**
1. **NO WORD** if T-UV-N fails.
2. **NOT DECIDABLE** if the power of D_UV < 0.80.
3. **U AND V DIFFER** if |D_UV| / sigma >= 2.
4. **U AND V AGREE AT MATCHED ACCELERATION AND MAGNITUDE** if |D_UV| / sigma < 2 and |D_UV - b_UV| / sigma >= 2.
5. Otherwise **NOT DECIDABLE**.

Stated now: G_m >= 2 sigma can also come from any excess that rises with separation (chance pairs, companions), since at
matched m low g_N is mostly wide s; S_m and V_m are printed beside it, and this lane does not decide g_N against s or v2.

## 8. Order, compute, output

This file is committed alone. Then the code (`fa1_common.py`, `fa1_power.py` mock-only plants, calibration, power,
twins, E1; `fa1_run.py` data rows; `fa1_check.py` second path; `fa1_words.py`), committed before any run. `fa1_power.py` runs
first and its output is committed before `fa1_run.py` forms any data Delta. One run each. `RESULT.md`: words first, plain
words, tables, two readings at equal strength, all caveats. Departures only in an append-only `DEPARTURES.md`, each written
before the number it affects. Run as `caffeinate -i nice -n 17 python3 -I -B <script>`, one process at a time, no network;
large arrays in `_external_data/dr4fa1_work/` (never added to git).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
