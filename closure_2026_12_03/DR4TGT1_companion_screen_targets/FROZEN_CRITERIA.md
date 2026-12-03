# DR4TGT1 frozen criteria: a target list for a companion-screening campaign of clean, bright Gaia DR4 wide binaries

Frozen 2026-12-03, before any pool was counted or any list built by this lane. **Planning product, information only.** No
registered word changes (the DR4 wide-binary labels and DR4CS1's word stay UNDECIDED on both footings). Nothing is adopted.
kappa = 1/2 and 5.41 FITTED. Footings (canonical a0 = 9.36e-11, alt a0 = 1.13e-10) never pooled. Rule 6 stays ADOPTED. No
sentence of this lane says data confirm, support, rule out or close anything. No network, no new data.

**Why.** DR4UX1 / DR4CP1 / DR4TS1: the excess rises with separation by about the slight-boost (TP6) size, but hidden inner
companions make the same rise, and in clean pairs Gaia alone cannot tell (power 18 of 100). DR4TS1: what would change the
answer is screening companions in the clean pairs already in hand (ground-based radial velocities, high-resolution imaging).

## 0. Blindness rule (asserted in code)

Selection and ranking use **non-velocity columns only**. The selection code reads pair columns through a guard that raises on
any of: `v_perp_kms`, `pmra`, `pmdec`, `radial_velocity`, `radial_velocity_error`, `vtilde`, `r_b`, `dmu`, `delta_mu`,
`n_rv` (any column whose name contains `pm`, `vel`, `v_perp`, `vt` or `rv`). No pair's relative velocity, proper-motion
difference, vtilde or r_b is read or formed when choosing or ranking. The leverage step (section 2) uses synthetic velocities
of mock skies only (DR4CP1's machinery imported unchanged); it forms no statistic of any real pair's velocity.

## 1. The clean, bright pool (non-velocity cuts)

Inputs (read-only, hashes checked against the committed build records): sample U = DR4SX1's `sx1_sample_U.csv` (d < 250 pc,
sha256 d33195d2..., recorded in `DR4SX1_rb_outside_2_30_kau/sx1_build.json`); sample V = DR4UX1's `ux1_sample_V.csv`
(250-500 pc, sha256 f1e214a6..., recorded in `DR4UX1_union_rise_with_separation/ux1_build.json`; kept by DR4UX1 in session
scratch only, so this lane reads that copy after checking its hash, and the RESULT says how to rebuild it with
`ux1_build.py`). Per-star columns from the samples' `stage_A.npz` (source_id, ra, dec, parallax, phot_g_mean_mag, bp_rp,
ruwe only). A pair enters the pool if all hold:

- 0.3 <= s < 30 kAU (projected separation, the samples' `sep_kAU`);
- **fainter star G <= G_lim, G_lim = 13.0 (PROVISIONAL; bracket 12.0 and 14.0)**: the limit for a 10-30 m/s radial velocity per
  epoch in about 15-45 min on a 2-4 m high-resolution spectrograph;
- **low RUWE on both stars**: RUWE of each star <= the sample's lowest RUWE_max tercile edge over its 0.3-30 kAU pairs (DR4CP1's
  edges, recomputed the same way: U 1.0198, V 1.0122). Information variant (counts and minimum N only): both RUWE < 1.2;
- angular separation > 4 arcsec;
- both stars pass DR4CS1's Q2 (not over-luminous: M_G >= ridge - 0.35 mag, `cs1_field` functions against DR4CS1's committed
  field tables, exactly as DR4CP1's `cp1_common.load_nonvel` computes it);
- hemisphere: N if the brighter star's Dec >= 0, else S; both declinations are listed.

Counts are printed per sample, per hemisphere and per bin (close 0.3-2 kAU, wide 2-30 kAU, and DR4CP1's 12 bins), for G_lim
12 / 13 / 14 and the RUWE < 1.2 variant.

## 2. Leverage (mock skies only)

- Machinery: DR4CP1's `cp1_skies.setup` / `conditioned_sky` (DR4SX1 / DR4SR1 / DR4UX1 code, imported unchanged; V with the shell
  conditioning). Hypotheses: H0 (Newton), TP6_canonical, TP6_alt, CMP (companions alone, DR4OF1's term (d): a pair carries a
  companion if u < RUWE_max percentile rank in its sample; orbital velocity x sqrt(1.26), +0.100 km/s per axis) and BCMP
  (TP6 canonical on top of CMP). 100 skies per hypothesis per sample, seeds 20261231000 + k.
- **Screen:** in every CMP / BCMP sky, each companion-carrying pool pair is detected with probability e (independent uniform,
  seed [sky seed, 777]) and removed; e = 0 (no screen), 0.50, 0.80, 0.95. The companion flags are captured from the sky's own
  final draw (wrapping `boost_add`, no change to the draw).
- **Statistic:** coarse two-bin r_b (0.3-2 and 2-30 kAU; DR4SX1's fast ratio, model medians from DR4SX1's extended thermal model
  over the same ranges) on the pool; rise R = r_b(wide) - r_b(close); Delta R = R - mean over the 100 H0 skies.
- **Per-pair variances** (per sample): a^2 = Var_H0(r_b close) x N_close(pool), b^2 = Var_H0(r_b wide) x N_wide(pool). For N_c
  close and N_w wide screened pairs, of which a fraction e f_c is removed (f_c = mean companion probability in that pool bin):
  sigma_R^2 = a^2 / (N_c (1 - e f_c)) + b^2 / (N_w (1 - e f_w)), per sample; samples combined inverse-variance with N split
  between samples in proportion to their pool counts in each bin.
- **Residual companion bias:** b(e) = mean over CMP skies of Delta R on the screened full pool (combined over samples with the
  same weights).
- **3 sigma rule (per footing f, per e):** the smallest total N = N_c + N_w (split optimised on a grid of N_c / N in steps of
  0.01) with S_f / sigma_R >= 3, S_canonical = +0.026, S_alt = +0.031; **and** |b(e)| <= S_f / 3 (residual companions no larger
  than the error at that N). If the bias condition fails: "no N suffices at this efficiency". If the minimum N_c or N_w exceeds
  what the pool holds in that bin: "not achievable within the pool" (the hypothetical N is still printed). Printed for every
  G_lim bracket and the RUWE variant.
- Information: mean Delta R of TP6 and BCMP-screened skies on the full pool (the pool's own TP6-size rise in this statistic) and
  the fraction of BCMP-screened skies with Delta R / sigma_R(full pool) >= 3.

## 3. Ranking rule (the list)

- Cost per pair (PROVISIONAL): E = 3 epochs; per star per epoch t = max(3, 15 x 10^(0.4 (G - 12))) min + 5 min overhead; times
  the transit airmass X = 1 / cos(|Dec - phi|), phi = +28.8 deg (N list) or -29.3 deg (S list); cost = E X sum over both stars.
- Queues: (sample U / V) x (close / wide), each sorted by cost ascending (ties: source_id1). Greedy: at each step take the queue
  head whose addition gives the largest gain in combined precision sum_s 1 / sigma_R,s^2 per unit cost (sigma from section 2's
  a^2, b^2 at e = 0.80, each queue started with its 5 cheapest pairs). Rank = order taken. The list keeps at most 2,000 pairs.
- Columns: rank, source_id1, source_id2 (Gaia DR4), ra1, dec1, ra2, dec2 (0.001 deg), G1, G2, bp_rp1, bp_rp2, d_pc, s_AU,
  theta_arcsec, ruwe1, ruwe2, hemisphere, sample, bin, cost_min. Public catalogue quantities only.

## 4. Twins (selection code)

- **TWv (velocity columns deleted):** the selection re-run on a copy of each sample CSV with `v_perp_kms` and `n_rv` deleted, and
  on a copy of each `stage_A.npz` holding only the seven allowed columns. Pass: the list CSV is byte-identical (sha256).
- **TWg (planted magnitude):** in memory, the fainter star of the list's rank-1 pair is set to G = 13.5 and the fainter star of
  the pool-excluded pair with the smallest G_faint above 13.0 (that passes every other cut) is set to G = 12.0. Pass: the first
  pair leaves the list, the second enters, and the relative order of every other row of the same hemisphere is unchanged.
- **TWk (key guard):** a forbidden column requested through the guard raises. Pass: it raises.

## 5. Screening needs (section of RESULT, from memory, PROVISIONAL, bracketed)

RV precision, epochs and span to exclude inner companions adding 0.05-0.1 km/s; imaging contrast and inner working angle for
5-200 AU at these distances; total telescope time for the minimum N (or for the whole pool if no N suffices).

## 6. Files and compute

`tgt1_select.py` (pool, counts, ranking, list, twins), `tgt1_leverage.py` (skies and minimum N), outputs `tgt1_*.json/.out`,
`DR4TGT1_targets.csv`, `README_targets.md`, `RESULT.md`. Skies in session scratch only. `caffeinate -i nice -n 17 python3 -I -B`,
at most 2 workers. Commits local, explicit paths: this file alone, then code and outputs, then result and list.
