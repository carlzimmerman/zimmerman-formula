# DR4PZ1 frozen criteria: the DR4 parallax zero point propagated through the real wide-binary samples U and V (POST HOC)

Frozen 2026-12-03, before any script of this lane was written and before any Q1 or Q2 number was computed. **POST HOC, not
blind, information only.** The mock-shell bracket (DR4CS1 D-CS1-PB09), DR4NF1's +-0.044 mas data-only shift, OCR1's relation and
DR4UX1's near-far numbers are already on record and were read before this file was written. The registered DR4 wide-binary
labels stay UNDECIDED on both footings; the frozen chain (`prep_2026/gaia_dr4_prep/wide_binary_pipeline.py`, the builder) is not
changed. kappa = 1/2 and 5.41 FITTED. Canonical (a0 = 9.36e-11) and alt (1.13e-10) footings never pooled. Rule 6 and P9 stay
ADOPTED. Nothing is adopted. No sentence of this lane says data confirm, support, rule out or close anything.

## 0. Disclosure (what was seen before freezing)

- DR4UX1 RESULT and criteria: pools U close +0.0377 +- 0.0063, mid +0.0545 +- 0.0090; V close +0.0606 +- 0.0081, mid +0.1071 +-
  0.0073; mid-pool z(V - U) = +4.55; rises +0.0168 / +0.0465. DR4NF1's item 4 (gamma-hat moves of 0.000-0.020 under +-0.044 mas,
  data only, references unchanged). DR4CS1 `post_build/cs1_plx_bracket.out` (mock shell: r_b moves by -0.022 to -0.028 for
  +0.044 mas). OCR1 `ocr1_d1_diag.out`: 12,088 Cepheids, weighted fit p_DR4 = 0.9910 p_DR3 - 0.0441 mas, no error stated, DR3
  parallaxes mostly below 1.6 mas (a faint, distant population unlike ours). DR4LIT3 SCAN.md item 4 (a PROVISIONAL web summary:
  DR4 quasar mean parallax about -48 microarcsec against about -21 in DR3; never a measured input here).
- The two extracts' columns and their floors (both select parallax > 3.5 mas). No DR3 parallax exists on disk for the shell's
  stars (the shell's DR3 file holds positions and proper motions only). No matched-star count and no DR3-DR4 parallax difference
  had been formed by this lane.
- Inputs copied to `_external_data/dr4pz1_inputs/` (never added to git); sha256 in `INPUTS_SHA256.txt`.

## 1. Q1: DR4 minus DR3 parallax for stars like ours

- Files: `real_research/data/widebinaries/dr3_extract/stage_A.npz` (DR3) and `real_research/data/widebinaries/dr4_extract/stage_A.npz`
  (DR4), read-only.
- **Matching rule:** identical source_id in both files; kept only if |G_DR4 - G_DR3| < 0.2 mag and the DR4 position lies within
  0.3 arcsec of the DR3 position propagated by the DR3 proper motion over 1.5 yr (J2016.0 to J2017.5). The number matched by id
  and the number kept are printed.
- **Quality cuts (stars like ours), all on both releases unless said:** G < 17; RUWE < 1.4; ipd_frac_multi_peak <= 2; |b| > 15 deg;
  DR4 parallax_over_error >= 40; DR3 parallax >= 4.0 mas (0.5 mas above both extracts' 3.5 mas floor, so the floor truncates the
  difference only for |Delta| > 0.5 mas).
- **Model M1 (primary):** Delta = p_DR4 - p_DR3 = c1 + (s1 - 1) pbar, pbar = (p_DR3 + p_DR4)/2, weighted least squares with weights
  1/(e3^2 + e4^2), iterated clipping of |residual| > 5 x 1.4826 MAD (at most 5 rounds). This is read as p_DR4 = s1 p_DR3 + c1, and the
  DR3-equivalent DR4 parallax is p_corr = (p_DR4 - c1)/s1. The shift at parallax p is delta_Q1(p) = (p - c1)/s1 - p.
- **Errors:** block bootstrap over HEALPix level-5 sky pixels (source_id // 2^35 // 4^7), 200 resamples, seed 20261242000 (primary);
  a plain star bootstrap is printed beside it.
- **Information (no word):** model M2 = M1 + g (G - 13) + k (bp_rp - 1); weighted mean and median Delta in bins of G (<10, 10-12,
  12-14, 14-16, 16-17), bp_rp (<0.8, 0.8-1.2, 1.2-1.8, 1.8-2.5, >= 2.5) and DR3 parallax (4-5, 5-7, 7-10, 10-20, 20-50, >= 50 mas);
  M1 again with DR3 parallax >= 5.0 mas and with pbar >= 4.0 (truncation checks); M1 on the member stars of U alone.
- **Coverage limit (said now):** Q1 covers parallax >= 4 mas (d <= 250 pc). Sample V's stars (2-4 mas) need M1 extrapolated; the
  scale term carries that extrapolation.
- **The DR3 absolute zero point bracket:** no file in the repository gives a numerical DR3 zero point for stars like ours (the
  Lindegren et al. 2021 citation file holds bibliographic metadata only; OCR1 gives DR4 relative to DR3). It is therefore carried
  as a **symmetric scan, b3 = -0.040 and +0.040 mas** (p_true = p_DR3 + b3), chosen wide enough to hold the DR3 bright-star values
  commonly quoted in the literature (recalled, not read from a file). Said as a symmetric scan wherever it is used.

## 2. Q2: the shift through the real samples

- **Samples:** U = `real_research/data/widebinaries/dr4_extract_bulk/sx1/sx1_sample_U.csv` (23,524 pairs; stars from
  `real_research/data/widebinaries/dr4_extract/stage_A.npz` and `stage_G_corr_primary.npz`); V = `_external_data/dr4pz1_inputs/asx1_sample_V_copy.csv`
  (27,418 pairs, sha256 must begin f1e214a6aaa8221a; stars from the shell side root `real_research/data/widebinaries/dr4cs1_shell/side/real_research/data/widebinaries/dr4_extract/`).
- **Transform:** every DR4 parallax p -> p_corr = a p + b. Per pair, with the builder's formulas (`build_catalog.frozen_cuts`):
  d_i = 1000/p_i, dist = (d1 + d2)/2, sep_au = d1 x theta (theta from the catalogue), M_i = mass_of_MG(G_i - 5 log10(dist/10)),
  v_perp = 4.74047 x |Delta mu| x dist/1000 (Delta mu from stage A), vtilde = v_perp / sqrt(G M_t / sep).
  Check K0: at (a, b) = (1, 0) the recomputed sep_kAU, d_pc, M1, M2, v_perp equal the catalogue columns to a relative 1e-9.
- **Scan list (pre-declared):** S0 (1, 0) as registered; S1 Q1 alone (1/s1, -c1/s1); S2 / S3 Q1 with the DR3 bracket ends
  (1/s1, -c1/s1 - 0.040) and (1/s1, -c1/s1 + 0.040); S4 (1, +0.044) OCR1's offset; S5 (1, +0.048) the PROVISIONAL public quasar value;
  S6 (1/0.991, 0.044/0.991) OCR1's full relation with its scale term. Information: S7 (1, -0.044) the sign mutant on the data.
  Q3 grid: constant shifts b = -0.200 to +0.500 mas in steps of 0.025 (a = 1).
- **Statistic (DR4UX1's):** bins (kAU) 0.3-0.5-0.75-1-1.5-2 | 2-3-5-7-10-15-20-30 | 30-40-50-100; r_b per bin = median(vtilde <
  6) / model median - 1 against DR4SX1's extended thermal model (`sx1_model.extended_model("thermal")`; `rb_fast` = DP8's ratio);
  Delta_b = r_b - mean r_b of 64 conditioned Newton + noise + perspective skies; sigma_b^2 = sigma_boot^2 + SD_N^2/64, sigma_boot from
  100 pair bootstrap resamples (seed 20261243000 + 1000 x sample index + scan index). Pools close (5 bins), mid (7 bins), level
  (the 12 bins 0.3-30 kAU), inverse-variance weighted; **rise = mid - close**. **Near-far difference D = mid_V - mid_U**,
  z = D / sqrt(s_V^2 + s_U^2) (DR4UX1's mid-pool difference, +4.55 sigma as registered). The far pool is printed only.
- **Newton reference recomputed for the shifted pairs:** DR4SX1's conditioned-sky machinery (orbit pool, noise Cholesky, perspective,
  rejection on the cuts that act on noise or velocity) with the pairs' d, s and masses from the transform; skies with ASX1's
  seeds (U 20261231000 + k, V 20261232000 + k, the H0 stream). **Check K1:** at S0 the lane's sky copy reproduces ASX1's stored H0
  skies (`_external_data/dr4pz1_inputs/asx1_skies_{U,V}.npz`) exactly. **Check K2:** at S0 the pools reproduce DR4UX1's within 0.003 in
  value and 25 % in error (different bootstrap stream; U's sky seeds differ from DR4SX1's).
- **Variant A (membership fixed, primary):** the same pairs; in the skies the cuts are evaluated on the raw parallaxes the selection
  actually used (p_raw = (p_corr - b)/a of each mock star), and sk, vtilde are formed from the corrected ones.
- **Variant B (re-selection, information):** within the union of U and V on disk, pairs are re-assigned by the corrected dist
  (< 250 -> U', 250-500 -> V'), and the corrected 0.3 < s < 100 kAU and 0.464 < M_t < 4.31 Msun are re-applied; the skies condition
  on the corrected values with the standard windows. Pairs that would enter from outside the union (raw dist >= 500 pc, or raw s or
  M_t outside the ranges) are not on disk; their number is estimated from V's raw-distance density in its outer 10 pc and printed.
  Each pair keeps its own sample's other cuts. B runs on the scan list and the grid if the whole lane stays under 2 h of compute;
  else B is reported as not run with the reason.
- **Printed per scan value, as numbers without a word:** level, close, mid, rise of U and of V, their changes from S0, D and z,
  combined rise (inverse variance) and pair counts (B).
- **gamma-hat (information, registered labels unchanged):** the registered 7,416-pair catalogue
  (`dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/wide_binaries_dr4.csv`, sha256 43badf73ec687097...) recomputed per scan
  value S0, S1, S4, S5, S6 (membership fixed), each run through a byte copy of the frozen pipeline CLI inside this lane's run folder
  (default seed), per footing. Check: S0 reproduces the registered gamma-hat 1.1375 / 1.1575.

## 3. Q3 and the word

- On the variant-A grid, delta_0 = the zero of D(b) by linear interpolation between grid points; sigma(delta_0) = sigma_D(delta_0) /
  |slope|, slope from a straight-line fit to D over grid points within +-0.1 mas of delta_0; delta_2 = where z(b) crosses 2 (the
  smallest such b above the S0 side). If D does not cross zero on the grid, delta_0 is "beyond the grid".
- **Allowed range:** [min_t (delta_Q1(p_t) - 2 sigma_t) - 0.040, max_t (delta_Q1(p_t) + 2 sigma_t) + 0.040], t = U, V, p_t the median
  member-star parallax of sample t, sigma_t the block-bootstrap SD of delta_Q1(p_t). The OCR1 and PROVISIONAL values are scanned but
  do not define the range.
- **Words (one reading; r_b carries no a0, so the word is the same on both footings and is printed per footing):**
  - **ZERO POINT CARRIES THE NEAR-FAR DIFFERENCE:** |z| < 2 at some b inside the allowed range (grid points inside the range and
    the range ends by interpolation), and the twins pass.
  - **CARRIES PART:** D falls by at least a third of D(S0) at some allowed b, but |z| >= 2 at every allowed b.
  - **DOES NOT CARRY IT:** D stays above two thirds of D(S0) at every allowed b.
  - **NO WORD** if a twin misses its pass mark (the rule's reading printed beside).
- Variant B is read with the same rule as information only.

## 4. Twins (pass marks stated first; 10 seeds each, pass = 8 of 10; seeds 20261244000 + 100 j + k, + 10000 for V)

- **TPa planted offset:** a Newtonian mock of U and V: true pairs = the real pairs transformed by b_p = +0.150 mas; one conditioned
  H0 sky each, observed DR4 parallaxes = true + noise - 0.150 (cuts on these); the twin is analysed exactly as the data on the grid
  against the data's variant-A references. Pass per seed: |delta_0 - 0.150| <= 2 sigma(delta_0).
- **TPb no offset:** the same with b_p = 0. Pass per seed: |z(0)| < 2 and |delta_0| <= 2 sigma(delta_0).
- **TPc sign mutant:** on each TPa mock, the shift applied with the wrong sign (b = -0.150). Pass per seed: |D(-0.150)| > |D(0)|.

## 5. Second path

Analytic per pair: Delta ln vtilde = alpha_i Delta ln dist_i with alpha_i = 1.5 - 0.5 dln M_t/dln dist (from mass_of_MG, numerical
derivative; the constant 1.25 of D-CS1-PB09 printed beside), against the full recomputation, for S4 and S6, both samples. Pass:
|analytic - full| <= 0.10 |full| for at least 95 % of pairs in each sample (the 1.25 constant's fraction printed as information).

## 6. What this cannot do (said now)

Q1 measures DR4 relative to DR3 only, over d <= 250 pc; V's stars need an extrapolation. The DR3 absolute point is a symmetric scan.
Zero-point variations with position, magnitude and colour beyond M1 are not propagated (M2 printed as information). Only a
parallax-proportional distance error is modelled; the r_b reference is thermal-eccentricity Newton. Statistical errors only.

## 7. Files, compute, order

This file committed alone first. Then `pz1_q1.py`, `pz1_scan.py` (Q2, Q3, twins, second path), `pz1_gamma.py`, outputs `.out/.json`,
`INPUTS_SHA256.txt`, RESULT.md, DEPARTURES.md (append-only). Large arrays in session scratch. `caffeinate -i nice -n 17 python3 -I -B`,
at most 3 processes, under 3 GB. No network. Local commits, explicit paths only.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
