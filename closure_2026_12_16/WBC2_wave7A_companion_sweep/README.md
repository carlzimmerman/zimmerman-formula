# WBC2 — wave7A Gaia DR4 wide-binary companion sweep (2026-12-16)

Search of the **13,413 wave7A DR4 wide binaries not already covered** by our 8,769-pair DR4
candidate cones (`candidates_dr4.csv`) for co-moving third stars, using the repository's own
bulk cone-fetch + cut-13 screen (the same technique as WBC1):

1. pairs: `wave7A_dr4_wide_binaries_catalog.csv` (Devine DR4 compendium) minus overlap with
   `candidates_dr4.csv`; astrometry of the 26,826 pair stars from Gaia DR4 `all_source_astrometry`.
2. cones: `w3_cones.py` (DR4BLK1) — 30 kAU/d all-source neighbour cones, ESA bulk repository,
   downloaded in 11 spatial chunks (nside-8 HEALPix grouping; chunks c00-c10).
3. screen: `wbc2_screen.py` — cut-13 literal + orbit-aware criteria vs the nearer component,
   G < 22, DR4 `all_source_astrometry` reliability flags, `mass_of_MG` masses, v_rel vs v_esc.
4. novelty: VizieR (WDS, SUPERWIDE J/ApJS/247/66, Tian+2020 J/ApJS/246/4, El-Badry & Rix 2018,
   El-Badry+2021, NESSI, Moschella+2022, González-Payo+2023), SIMBAD, Gaia DR4 NSS tables
   (nss_acceleration_astro, nss_two_body_orbit, nss_resolved_pair, nss_multiplicity, nss_masses),
   local Chae CSV, wave7A catalogue, our DR4 catalogues.

## Counts

- 11 chunks, 13,413 pairs, **39,326,839 cone rows** (30 kAU/d).
- cut-13 candidate rows **20,253** (20,245 unique third stars), reliable all-source **68**,
  **reliable + bound (v_rel < v_esc): 30**.
- of the 30: **22 already catalogued** in at least one of WDS / SUPERWIDE / Tian+2020 / ER18 /
  ER21; **8 not** in those catalogues + SIMBAD.

## The 8 not previously catalogued (see `WBC2_new8.csv`)

| chunk | pair_id | third_sid | G | θ (″) | sep (AU) | d (pc) | v_rel/v_esc | ruwe | AEN | ipd | DR4 NSS | status |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| c10 | 994 | 6798197072173560320 | 18.52 | 86.0 | 9,560 | 111.2 | 0.24 | 1.01 | 0.00 | 0 | none | **clean new candidate** |
| c02 | 89 | 1363126412484710656 | 20.05 | 139.1 | 19,921 | 143.2 | 0.49 | 1.00 | 0.00 | 0 | none | **clean new candidate** |
| c04 | 644 | 2897819244975177344 | 19.52 | 81.8 | 13,217 | 161.6 | 0.50 | 1.02 | 0.00 | 0 | two_body_orbit (C itself; P = 1083 d, a = 1.59 mas) | **new candidate; C is an astrometric binary** |
| c01 | 637 | 987835129391636992 | 19.70 | 4.24 | 706 | 166.3 | 0.58 | 1.06 | 0.93 | 0 | none | **new candidate** (AEN 0.93) |
| c09 | 695 | 5996666259636826880 | 20.37 | 23.0 | 4,040 | 176.0 | 0.71 | 1.05 | 1.32 | 0 | none | new candidate (AEN 1.32, plx 12%) |
| c06 | 500 | 4082412078941819904 | 14.29 | 47.0 | 8,860 | 188.5 | 0.23 | 9.54 | 1.78 | 5 | multiplicity | flagged (bad RUWE/IPD; host A–B is also an NSS resolved pair) |
| c09 | 339 | 5863177164238232192 | 19.88 | 19.3 | 1,940 | 100.7 | 0.25 | 0.85 | 0.00 | 45 | multiplicity + resolved_pair | flagged (IPD 45; C paired to another NSS star; host A–B NSS) |
| c02 | 612 | 1701920510898418688 | 17.38 | 33.8 | 5,846 | 173.2 | 0.30 | 1.38 | 0.88 | 39 | multiplicity + resolved_pair | flagged (IPD 39, RUWE 1.38; C paired to another NSS star) |

Clean novelty criteria: not in WDS/SUPERWIDE/Tian/ER18/ER21/NESSI/Moschella/González-Payo,
no SIMBAD match at C, no DR4 NSS entry linking C to A/B, ipd_frac_multi_peak = 0 and RUWE ≤ 1.4.
Local kinematic box check (|Δπ| < 1σ, Δμ < 1 mas/yr, G < 20, non-members): 0 other stars for all 8.

## Files

- `WBC2_all30.csv` — all 30 reliable+bound candidates with metrics, catalogue flags, SIMBAD and NSS status.
- `WBC2_new8.csv` — the 8 not catalogued in the literature catalogues checked.
- `WBC2_chunk_counts.csv` — per-chunk cut/reliable/bound counts.
- `WBC2_run_chunk.sh` — chunk runner (bulk cone fetch with `w3_cones.py`, then the screen); set
  `WBC_WORK` to a scratch dir holding `stage_A_*.npz` and `pairs_<chunk>.csv`, `PY` to the interpreter.
- `wbc2_screen.py` — cut-13 + DR4 reliability + v_rel < v_esc screen (shared with WBC3).
- `wbc2_novelty.py`, `wbc2_novelty2.py`, `wbc2_novelty3.py` — VizieR/SIMBAD fetch and the parsers
  that decide whether C is catalogued (novelty3 gives the flags used here). They read `WBC_WORK`.
- Not committed: chunk FITS, raw VizieR tables and the pair/stage-A inputs (scratch only, ~13 GB).
  The DR4 NSS look-ups have no saved script.

Information only; no gate word changes. Continuing with a Chae-sample wave.

## Review note (2026-12-17)

- No frozen criteria were committed before this run, and it ran no proper-motion decoy cones.
  WBC5's decoy rate (8.6e-5 reliable+bound false positives per cone) predicts about 1.2 chance
  hits in this wave's 13,413 cones, so the uncatalogued rows are candidates, not discoveries.
- Boundness uses projected separation and on-sky velocity only (no radial velocity). DR4 parallax
  errors at ~150 pc leave the line-of-sight depth uncertain by ~0.1-0.5 pc (tens to hundreds of kAU).
