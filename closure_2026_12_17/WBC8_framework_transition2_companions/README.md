# WBC8 — framework transition-regime companion sweep, second block (2026-12-17)

Frozen criteria: `FROZEN_CRITERIA.md` (committed alone before any fetch/screen result of this
lane: `bd3a2e5fa7`, pushed). All counts below follow those criteria.

## Sample and method

Of the 35,418 Chae wide-binary pairs still unused after WBC3 (10,000 random), WBC4 (all 3,804 with
y_pair < 1) and WBC7 (10,000 lowest y_pair), this lane searches the **next 10,000 pairs with the
smallest pair-frame Newtonian acceleration** y_pair = G(M1+M2)/(s² a0): y_pair 21.886–93.639
(10 spatially coherent HEALPix nside-8 chunks of 1,000 pairs, `wb8_01`–`wb8_10`). Same screen as
WBC3/WBC4/WBC7: `w3_cones.py` 30 kAU/d Gaia DR4 all-source cones, cut-13 literal + orbit-aware
third-star criteria, DR4 all_source_astrometry reliability flags, `mass_of_MG` masses, Newtonian
v_rel < v_esc, plus a0-line columns (a0 = 9.36e-11 m/s² canonical).

## Counts

- 10 chunks: **21,204,295 cone rows**; 25,495 cut rows (13,072 unique third stars); reliable 176;
  **reliable+bound 148**; reliable+bound_fw 150.
- Cleaning (|Δπ|/max(πA,πB) < 0.10, θ_min > 0.1″, sep ≤ 32,000 AU, π_C > 0): **146 rows** (145
  Newtonian bound + 1 framework-only).
- Gaia DR4 NSS: 142 / 146 entries. **4 no-NSS**: 1 catalogued (SUPERWIDE: wb8_05-664), **2 clean**,
  1 framework-only candidate.
- Tiers: nss 142, catalogued 1, **clean 2**, framework_only 1.

## Clean new candidates

1. **wb8_07-900 — Gaia DR4 5083637095296287488** (host pair 4087995197146540544 /
   4087995192835180928): G 15.31; 137.37″ = 15,520 AU at 112.98 pc; v_rel 0.419 vs v_esc 0.659 km/s
   (ratio 0.636); y_fw = 0.997, **boost_fw = 1.190**, vtilde_fw = 0.756 (a0-line transition
   regime); RUWE 1.011, AEN 0.017, ipd 0, 160 transits; no DR4 NSS entry; no WDS/SUPERWIDE/Tian/
   ER18/ER21/NESSI/Moschella/González-Payo match; SIMBAD query unavailable at vetting time.
2. **wb8_09-46 — Gaia DR4 6736271134195442304** (host pair 6736294395734484480 /
   6736294400055660800): G 17.15; 35.51″ = 5,062 AU at 142.54 pc; v_rel 0.437 vs v_esc 1.247 km/s
   (ratio 0.355); y_fw = 10.73, boost_fw = 1.023, vtilde_fw = 0.490; RUWE 1.062, AEN 0.231, ipd 0,
   69 transits; no NSS; uncatalogued in the eight catalogues; SIMBAD unavailable.

## Framework-only candidate (not clean)

- **wb8_10-373 — 5878933715599775488**: G 20.64; 153.93″ = 29,345 AU at 190.64 pc; Newtonian
  ratio 1.45, but a0-line bound (y_fw = 0.161, boost_fw = 1.640, vtilde_fw = 1.251 < √2);
  RUWE 1.218, AEN 4.38 → fails clean quality cuts.

(wb8_02 pair 21 is also framework-only but fails host-pair parallax consistency, pair_plx_rel 0.343;
wb8_10 pair 736 has θ_min = 1.2e-5″ and is excluded by cleaning.)

## Controls and caveats

No decoy cones; WBC5's decoy rate (8.6e-5) predicts ~0.86 chance reliable+bound hits in 10,000
cones. Boundness is projected and 2-D; masses from `mass_of_MG`; no RVs. SIMBAD TAP/CDS was
unavailable during vetting (`Page unavailable — CDS`). Information only; adopts nothing; changes no
gate word.

## Files

- `WBC8_final_tiered.csv` — all 146 cleaned candidates with metrics, framework columns and tier.
- `WBC8_new3.csv` — the 2 clean + 1 framework-only candidates.
- `WBC8_chunk_counts.csv` — per-chunk counts.
- `WBC8_gravity_figure.png` — companion plane on the Newtonian and a0-line gravity curves plus the
  framework γ(y) panel (all uncatalogued candidates WBC2–WBC8).
- `WBC8_cutouts.png` — PS1/DSS2 128″ cutouts for the 3 new candidates (clean first).
- `WBC8_screen_fw.py`, `WBC8_run_chunk.sh`, `WBC8_framework_figure.py`,
  `WBC8_cutout_montage.py` — screen, runner and figure scripts (env-var paths only).
