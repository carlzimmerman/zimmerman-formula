# WBC4 — Framework low-acceleration companion sweep (2026-12-16/17)

First companion wave run **inside the Zimmerman framework's low-acceleration regime**.

## Framework selection

Canonical a0 = 9.36e-11 m/s² (`A0_CAN`, rho_DE / cH_Lambda footing; alt 1.13e-10 `A0_ALT`).
The framework interpolation is the a0-line

  g_obs² = g_N² + a0 g_N  (equivalently v_circ,N² = GM/s, boost = (1 + 1/y)^{1/4}, y = g_N/a0).

From the 49,222 Chae pairs still unused after WBC3 we kept every pair whose **pair** Newtonian
internal acceleration g_N = G(M1+M2)/s² is below a0: **3,804 pairs** (a_N < a0; median pair
y = 0.238, range 0.005–1.00; median pair separation ~15 kAU). These are exactly the pairs where
the framework predicts a velocity boost > 1. Split by HEALPix into 10 chunks of ~380 pairs and run
through the same bulk 30 kAU/d Gaia DR4 cone fetch (`w3_cones.py`) + cut-13 screen, with the
framework columns added (`WBC4_screen_fw.py`):

  y_fw = G(M_A+M_B+M_C)/(s² a0), boost_fw = (1+1/y_fw)^{1/4}, v_circ_fw = v_circ,N · boost_fw,
  v_esc_fw = √2 v_circ_fw, bound_fw = v_rel < v_esc_fw, vtilde_fw = v_rel / v_circ_fw,

plus the unchanged Newtonian v_rel < v_esc.

## Counts

- 3,804 pairs; **8,317,251 cone rows**; 26,936 cut candidate rows (20,974 unique third stars).
- Gaia DR4 reliable all-source: 5,293.
- reliable + Newtonian bound: **151**; reliable + framework bound_fw: **176**.
- Pair-consistency filter for the framework analysis (host pair |Δπ|/π < 0.1, θ > 0.1″,
  sep ≤ 32 kAU, π_C > 0): **117 clean fw candidates** (109 pairs), 116 also Newtonian-bound.
- Framework regime among the 117: y_fw < 1: 1; y_fw < 3: 3; y_fw < 10: 6.
- Gaia DR4 NSS: 108 / 117 have an NSS entry (85 linked to A/B); 9 no NSS → 5 catalogued
  (WDS / SUPERWIDE / Tian+2020 / ER21); **4 uncatalogued** (`WBC4_uncatalogued4.csv`).

## Framework-only bound candidate

- **la09-134**, third_sid `5915856205121098880`: G = 14.98, sep = 21,241 AU, d = 161.8 pc,
  v_rel = 0.474 km/s, Newtonian v_esc = 0.471 (bound_ratio 1.007 → Newtonian unbound),
  y_fw = 0.373, boost_fw = 1.385, v_esc_fw = 0.652, **bound_fw = True** (ratio_fw 0.73),
  vtilde_fw = 1.028, ruwe 1.06, AEN 0.017. It carries DR4 NSS multiplicity + resolved_pair
  entries with an inner 56 AU companion (not A/B), so not claimable as new.

## Transition-regime clean candidates (y_fw < 3)

| chunk | pair | third_sid | G | sep (AU) | y_fw | boost | vtilde_fw | bound_ratio | NSS |
|---|---|---|---|---|---|---|---|---|---|
| la01 | 217 | 359847478344113792 | 18.05 | 11,083 | 1.24 | 1.16 | 1.09 | 0.892 | mult+rp (inner 78 AU) |
| la09 | 134 | 5915856205121098880 | 14.98 | 21,241 | 0.37 | 1.39 | 1.03 | 1.007 | mult+rp (inner 56 AU) |
| la09 | 332 | 6152363325207946880 | 10.70 | 10,390 | 1.54 | 1.13 | 1.17 | 0.936 | mult |

All three are NSS-unlinked to A/B (DR4 NSS resolves C with another source), so none is new; the
remaining y_fw < 10 clean rows are Newtonian-regime compact companions.

## Four uncatalogued candidates (all high-ruwe / high-AEN; flagged, not clean)

| chunk | pair | third_sid | G | θ (″) | sep (AU) | d (pc) | bound_ratio | ruwe | AEN | ipd | ntr | SIMBAD |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| la01 | 4 | 10352730904258432 | 20.23 | 1.09 | 218 | 200.4 | 0.370 | 1.13 | 2.01 | 0 | 84 | — |
| la01 | 85 | 152390735360582784 | 20.31 | 35.38 | 6,371 | 180.1 | 0.779 | 2.27 | 13.75 | 0 | 76 | — |
| la03 | 281 | 2018146793889366272 | 11.14 | 8.22 | 1,298 | 158.0 | 0.669 | 3.10 | 0.81 | 0 | 131 | TYC 1613-511-1 |
| la09 | 82 | 5853787055746710528 | 14.18 | 6.16 | 803 | 130.4 | 0.367 | 5.17 | 0.93 | 38 | 148 | — |

No clean (ruwe<1.4, AEN<1) uncatalogued candidate in this wave.

## Retrofit of WBC1–3 new companions (a0-line columns)

| candidate | sep (AU) | y_fw | boost | vtilde_fw |
|---|---|---|---|---|
| BD+17 3346 C | 757 | 240 | 1.00 | 0.55 |
| w7 c10-994 | 9,560 | 0.73 | 1.24 | 0.27 |
| w7 c02-89 | 19,921 | 0.35 | 1.40 | 0.50 |
| w7 c01-637 | 706 | 186 | 1.00 | 0.81 |
| w7 c09-695 | 4,040 | 3.94 | 1.06 | 0.95 |
| w7 c04-644 | 13,217 | 0.64 | 1.26 | 0.56 |
| ch03-346 | 2,291 | 37 | 1.01 | 0.32 |
| ch09-80 | 949 | 309 | 1.00 | 0.40 |
| ch09-567 | 2,037 | 57 | 1.00 | 0.68 |
| ch09-973 | 121 | 8,853 | 1.00 | 0.75 |

## Files

- `WBC4_clean_fw117.csv` — 117 clean framework-bound candidates with pair consistency, NSS status,
  novelty flags and SIMBAD names.
- `WBC4_uncatalogued4.csv` — the four uncatalogued candidates.
- `WBC4_framework_regime_y_lt_10.csv` — the six clean candidates with y_fw < 10.
- `WBC4_chunk_counts.csv` — per-chunk counts.
- `WBC4_screen_fw.py`, `WBC4_run_chunk.sh` — screen + chunk runner. Set `WBC_WORK` (scratch dir
  with `stage_A_chae.npz`, `pairs_<chunk>.csv`) and `PY`. NSS and novelty steps have no saved script.
- la09-134's Newtonian bound_ratio 1.007 is inside the noise, and its parallax sits 2.3 sigma from
  the host's (~0.5 pc along the line of sight vs 21 kAU projected), so "framework-only bound" does
  not separate the two footings. la01-217's host pair differs by 8% in parallax (5.39 vs 4.96 mas).

Information only; no gate word changes.

## Review note (2026-12-17)

- No frozen criteria were committed before this run, and it ran no proper-motion decoy cones.
  WBC5's decoy rate (8.6e-5 reliable+bound false positives per cone) predicts about 0.3 chance
  hits in this wave's 3,804 cones, so the uncatalogued rows are candidates, not discoveries.
- Boundness uses projected separation and on-sky velocity only (no radial velocity). DR4 parallax
  errors at ~150 pc leave the line-of-sight depth uncertain by ~0.1-0.5 pc (tens to hundreds of kAU).
