# WBC7 — framework transition-regime companion sweep (2026-12-17)

Criteria frozen before any result of this lane: `FROZEN_CRITERIA.md` (commit `4754c2ce71`, pushed
alone). Everything below follows those criteria.

## Sample and method

Of the 45,418 Chae wide-binary pairs still unused after WBC3 (10,000 random pairs) and WBC4 (all
3,804 with pair-frame acceleration below a0), this lane searches the **10,000 pairs with the
smallest pair-frame Newtonian acceleration** y_pair = G(M1+M2)/(s² a0): y_pair 1.0–21.9, median pair
separation 2.7 kAU (a0 = 9.36e-11 m/s², canonical footing). That is the framework transition regime
just above a0 left after WBC4's y < 1 sample (a0-line boost (1+1/y)^{1/4} = 1.19 at y = 1, 1.07 at
y = 3, 1.02 at y = 20). Ten HEALPix nside-8 chunks of 1,000 pairs; same screen as WBC3/WBC4:
`w3_cones.py` 30 kAU/d Gaia DR4 all-source cones, cut-13 literal + orbit-aware third-star criteria,
DR4 all_source_astrometry reliability flags, `mass_of_MG` masses, Newtonian v_rel < v_esc, plus
framework a0-line columns (y_fw, boost_fw, v_circ_fw, v_esc_fw, vtilde_fw, bound_fw).

## Counts

- 10 chunks, 10,000 pairs, **23,599,946 cone rows**; 35,701 cut rows (19,183 unique third stars);
  reliable 935; **reliable + bound 282** (273 pairs); reliable + bound_fw 282 (a0-line adds and
  removes none at this level).
- pair-consistency cleaning (|Δπ|/π < 0.10, θ > 0.1″, sep ≤ 32 kAU, π_C > 0): **276 candidates**
  (267 pairs).
- Gaia DR4 NSS: 258 / 276 entries (243 linked to A/B); **18 have no NSS entry**.
- Of the 18 no-NSS: 10 catalogued (WDS / SUPERWIDE / Tian+2020 / ER18 / ER21), **1 clean
  uncatalogued**, **7 candidate-tier uncatalogued** (fail at least one clean quality cut).
- Tiers: nss 258, catalogued 10, candidate 7, **clean 1**.

## Clean new candidate — wb7_10-5

**Gaia DR4 6233808717027514624** (host pair A `6233808785747677824`, B `6233808824407848832`;
pair y_pair = 17.1, s = 2.78 kAU):

| quantity | value |
|---|---|
| G | 18.60 |
| separation | 39.64″ = 6,109 AU at d = 154.1 pc |
| v_rel / v_esc | 0.612 / 1.108 km/s = 0.552 |
| framework | y_fw = 7.18, boost_fw = 1.033, vtilde_fw = 0.755 (transition regime, 3.3% a0-line boost) |
| DR4 quality | RUWE 0.982, AEN 0, ipd 0, 71 matched transits |
| NSS / catalogues | no DR4 NSS entry; no WDS/SUPERWIDE/Tian/ER18/ER21/NESSI/Moschella/González-Payo match; SIMBAD: 2MASS J15524513-2705560 only (no companion designation) |

## Candidate-tier uncatalogued (7; flagged, not claim-grade)

| label | third_sid | G | sep (AU) | v_rel/v_esc | y_fw | boost | vtilde_fw | RUWE | AEN | ipd | ntr | fails |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| wb7_02-593 | 1121799175148463232 | 20.81 | 22,842 | 0.562 | 0.444 | 1.343 | 0.591 | 1.05 | 1.81 | 0 | 46 | AEN |
| wb7_03-860 | 2034967088384484352 | 20.56 | 1,005 | 0.151 | 199.5 | 1.001 | 0.213 | 1.08 | 2.53 | 1 | 71 | AEN |
| wb7_05-171 | 2947991442314729984 | 20.83 | 2,493 | 0.652 | 42.5 | 1.006 | 0.917 | 1.01 | 0.74 | 0 | 40 | AEN |
| wb7_05-565 | 3213116028284740608 | 17.59 | 538 | 0.137 | 1098.6 | 1.000 | 0.193 | 1.21 | 0.53 | 2 | 38 | RUWE |
| wb7_08-957 | 5606020395415995520 | 20.87 | 16,659 | 0.368 | 0.910 | 1.204 | 0.432 | 3.51 | 24.69 | 1 | 62 | RUWE, AEN |
| wb7_09-586 | 5995216862775570432 | 12.76 | 15,626 | 0.295 | 1.089 | 1.177 | 0.355 | 6.79 | 0.63 | 0 | 75 | RUWE |
| wb7_09-731 | 6065138895984798208 | 20.62 | 1,489 | 0.537 | 112.2 | 1.002 | 0.757 | 1.11 | 2.90 | 0 | 49 | AEN |

## Framework regime

Among the 276 cleaned candidates y_fw spans 1.04–1.6 × 10⁵. Three candidates sit in the a0-line
transition regime y_fw < 3: wb7_02-593 (y 0.44, boost 1.34), wb7_08-957 (y 0.91, boost 1.20),
wb7_09-586 (y 1.09, boost 1.18); all three are candidate tier (AEN 1.81; AEN 24.7/RUWE 3.5;
RUWE 6.8). The clean candidate sits at y_fw = 7.18 (boost 1.033). Figure `WBC7_gravity_figure.png`:
panel A v_rel vs separation with Newtonian and a0-line v_circ/v_esc curves (M = 1.5 M☉) and the
a0 regime shaded; panel B vtilde_N vs y_fw against the framework γ(y) (γ∞ = 1.1614, g_ext = 1.9a0).
`WBC7_cutouts.png`: PS1 i-band 128″ stamps (DSS2 Red south of −30°) with candidate and host A/B
marked (clean candidate first).

## Controls and caveats

No proper-motion decoy cones were run (declared): WBC5's decoy rate 8.6e-5 per cone implies ~0.86
chance reliable+bound hits in 10,000 cones. Boundness uses projected separation and 2-D velocity;
masses from `mass_of_MG`; no radial velocities. SIMBAD TAP was busy at the end of the run: the
wb7_09-731 SIMBAD line is unavailable, all other lookups completed. Information only; adopts
nothing; changes no gate word.

## Files

- `WBC7_all_cleaned276.csv` — all 276 cleaned candidates with metrics, framework columns, pair
  consistency, NSS flags, novelty and tier.
- `WBC7_new8.csv` — the 1 clean + 7 candidate-tier uncatalogued candidates.
- `WBC7_chunk_counts.csv` — per-chunk counts.
- `WBC7_gravity_figure.png`, `WBC7_cutouts.png` — figures.
- `WBC7_screen_fw.py`, `WBC7_run_chunk.sh`, `WBC7_framework_figure.py`, `WBC7_cutout_montage.py` —
  screen, chunk runner and figure scripts (`WBC_WORK`, `PY`, `WBC_REPO` env vars; no local paths).
- Not committed: chunk FITS, raw VizieR tables and staged arrays (scratch only).
