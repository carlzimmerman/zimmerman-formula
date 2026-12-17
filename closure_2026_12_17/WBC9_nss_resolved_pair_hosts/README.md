# WBC9 — NSS resolved-pair host hierarchy companion sweep (different technique, 2026-12-17)

Frozen criteria: `FROZEN_CRITERIA.md` (committed alone before any fetch/screen result of this
lane: `87963536fa`, pushed). This lane deliberately changes the host class and selection technique
relative to WBC1–WBC8: instead of wide binaries from Chae, the hosts are inner resolved binaries
from the Gaia DR4 NSS catalogue, so any accepted third star is a wide outer companion to a known
close pair.

## Host sample

`gaiadr4.nss_resolved_pair` rows with 5 < parallax < 10 mas (d = 100–200 pc) and 20 < separation_au
< 5000 (observed range 23–791 AU; median 370 AU), ordered by `bic` ascending, first **10,000 pairs**.
Component astrometry from DR4 `all_source_astrometry` (19,923 unique sources, all found);
`phot_g_mean_mag` from `gaiadr4.gaia_source` (19,869 found; 54 filled from `raw_g_mean_mag` plus the
median 0.002 mag offset). 10 spatially coherent HEALPix nside-8 chunks of 1,000 pairs.

## Counts

- 10 chunks: **16,576,710 cone rows**; 197,919 cut rows (99,479 unique third stars); reliable 44,099;
  **reliable+bound (Newtonian) 597**; **reliable+bound_fw 1,012** (the a0-line boost makes 415 more
  rows bound, mostly at wide separations).
- Cleaning (|Δπ|/max(πA,πB) < 0.10, θ_min > 0.1″, sep ≤ 32,000 AU, π_C > 0): **447 rows**
  (426 Newtonian bound + 21 framework-only).
- NSS status of the cleaned thirds (source_id in the four NSS tables OR `source_id_secondary` in
  `nss_resolved_pair`): 178 with NSS; 267 no-NSS (unique 266).
- Tiers: nss 178, framework_only 21, catalogued 54, candidate 28 (quality or novelty incomplete),
  **clean_pending_simbad 166 rows (165 unique third stars)**.

## Catalogue-vetted candidates (clean pending SIMBAD)

Of 219 quality-passing no-NSS thirds (RUWE ≤ 1.2, AEN ≤ 0.5, ipd ≤ 10, ntr ≥ 30, Newtonian bound),
**165 have no entry within 3″** in WDS, SUPERWIDE, Tian+2020, ER18, ER21, NESSI, Moschella+2022 or
González-Payo+2023 (catalogue hits among the 219: WDS 8, SUPERWIDE 21, Tian 31, ER18 14, ER21 4,
Moschella 1). SIMBAD TAP (both cfa and u-strasbg mirrors) was unavailable during vetting, so these
165 are recorded as **clean_pending_simbad** — they need a SIMBAD pass before being called clean.

Selected examples (label, third_sid, G, θ, sep AU, d pc, bound_ratio, y_fw, boost_fw, ṽ_fw):

| label | third_sid | G | θ″ | sep AU | d pc | ratio | y_fw | boost | ṽ_fw |
|---|---|---|---|---|---|---|---|---|---|
| wb9_09-783 | 6641904487879804928 | 5.99 | 18.42 | 2,405 | 130.6 | 0.44 | 41.44 | 1.01 | 0.62 |
| wb9_04-881 | 1827744777613053312 | 8.07 | 73.45 | 14,984 | 204.0 | 0.29 | 0.83 | 1.22 | 0.34 |
| wb9_04-461 | 1835999842188133760 | 8.92 | 65.22 | 8,610 | 132.0 | 0.55 | 3.44 | 1.07 | 0.73 |
| wb9_01-110 | 1139640404872687360 | 17.95 | 20.99 | 3,615 | 172.2 | 0.01 | 10.67 | 1.02 | 0.02 |
| wb9_09-873 | 4716538165967618048 | 13.43 | 8.93 | 952 | 106.6 | 0.03 | 99.32 | 1.00 | 0.05 |
| wb9_08-636 | 5560929698436312576 | 15.12 | 23.20 | 2,775 | 119.6 | 0.07 | 13.98 | 1.02 | 0.09 |
| wb9_03-421 | 1292683043249977472 | 12.80 | 20.17 | 3,876 | 192.1 | 0.07 | 7.58 | 1.03 | 0.09 |
| wb9_02-293 | 2152357405090236800 | 14.38 | 4.54 | 509 | 112.3 | 0.43 | 525.7 | 1.00 | 0.61 |

Full 165-row table: `WBC9_new165.csv`; all 447 cleaned rows with tiers and novelty flags:
`WBC9_final_tiered.csv`.

## Framework-only companions — found by the a0-line, rejected by Newtonian gravity

Of the 21 framework-only rows in the cleaned 447 (v_rel > v_esc,N but v_rel < v_esc,fw), 19 pass the
clean astrometry cuts, 17 are NSS-free, and after the eight-catalogue cross-match 7 are uncatalogued
(1 further is a Chae pair member and excluded), leaving **6 framework-only candidates** — companions
that a Newtonian bound test would throw away (bound_ratio 1.01–1.22) but the a0-line escape speed
(v_esc,fw = √2·boost·v_circ,N; y_fw 0.13–2.0, boost 1.11–1.71) admits:

| label | third_sid | G | θ″ | sep AU | d pc | ratio_N | y_fw | boost | ṽ_fw | RUWE | AEN |
|---|---|---|---|---|---|---|---|---|---|---|---|
| wb9_02-179 | 1018164126852111488 | 16.71 | 172.0 | 23,928 | 139.1 | 1.18 | 0.17 | 1.62 | 1.02 | 0.99 | 0.00 |
| wb9_04-455 | 2021665226774830464 | 19.27 | 62.5 | 10,014 | 160.2 | 1.15 | 1.33 | 1.15 | 1.41 | 1.02 | 0.00 |
| wb9_04-995 | 3345966990317651968 | 18.15 | 47.7 | 8,236 | 172.8 | 1.01 | 2.01 | 1.11 | 1.29 | 1.08 | 0.22 |
| wb9_06-149 | 3823907897294540800 | 17.05 | 125.5 | 20,384 | 162.4 | 1.22 | 0.23 | 1.52 | 1.13 | 1.02 | 0.10 |
| wb9_08-205 | 5586786565496589824 | 19.42 | 109.3 | 21,283 | 194.8 | 1.08 | 0.18 | 1.61 | 0.95 | 1.00 | 0.00 |
| wb9_09-353 | 6703363683184978944 | 15.47 | 171.4 | 17,873 | 104.3 | 1.21 | 0.22 | 1.54 | 1.11 | 0.99 | 0.00 |

None is in DR4 NSS, Chae, wave7A, or the eight wide-binary catalogues; all pass RUWE/AEN/ipd/transit
quality cuts; SIMBAD check pending (CDS unavailable). Figure `WBC9_framework_only_figure.png` shows
them lying between the Newtonian v_esc and the higher a0-line v_esc,fw curve; cutouts in
`WBC9_framework_only_cutouts.png`. Combined uncatalogued table: `WBC9_uncatalogued171.csv`
(165 Newtonian-bound + 6 framework-only).

## Controls and caveats

- `bound_ratio` is the Newtonian v_rel/v_esc; framework-boundness is `bound_fw` (v_rel < v_esc_fw),
  i.e. `vtilde_fw < √2`. Many wide-separation rows are framework-only by construction (boost up to
  5.96 at y_fw ≈ 8e-4); treat extreme-boost rows with the same caution as any projected 2-D bound.
- No decoy cones; WBC5 decoy rate 8.6e-5 implies ~0.86 chance reliable+bound hits per 10,000 cones.
- 98 of 446 thirds are `source_id_secondary` in `nss_resolved_pair` (already counted in NSS).
- SIMBAD pending for the 165 catalogue-vetted candidates; 28 rows in the `candidate` tier are
  quality-failing or novelty-incomplete.
- Information only; adopts nothing; changes no gate word.

## Files

- `WBC9_chunk_counts.csv` — per-chunk counts.
- `WBC9_final_tiered.csv` — all 447 cleaned candidates with tiers and novelty flags.
- `WBC9_new165.csv` — the 165 catalogue-vetted (SIMBAD-pending) uncatalogued thirds.
- `WBC9_framework_only6.csv` — the 6 framework-only (Newtonian-unbound, a0-line-bound) candidates.
- `WBC9_uncatalogued171.csv` — combined 165 + 6 uncatalogued candidates.
- `WBC9_framework_only_figure.png`, `WBC9_framework_only_cutouts.png` — framework-only gravity
  confirmation figure and cutout montage.
- `WBC9_cutouts.png` — PS1/DSS2 128″ cutouts for 8 selected candidates with host A/B marked.
- `WBC9_screen_fw.py`, `WBC9_run_chunk.sh` — screen and chunk runner (env-var paths only).
