# WBC12 — NSS resolved-pair host hierarchy companions, block 3 (rows 20,001–30,000)

2026-12-17. Information only; adopts nothing; changes no gate word. Frozen criteria pushed before
the run: `5b433a3ab1` + metadata fix `3782f4ec1c` (`FROZEN_CRITERIA.md` in this folder).

## Sample and run
- Hosts: Gaia DR4 `nss_resolved_pair`, 5 < parallax < 10 mas, 20 < separation_au < 5000, ordered
  by `bic` ascending, rows 20,001–30,000 (WBC9 1–10,000; WBC11 10,001–20,000). 10,000 pairs,
  19,955 unique component sources; separation 20–793 AU (median 195 AU). Ten HEALPix nside-8
  chunks of 1,000 pairs (`wb12_01`–`wb12_10`).
- Same frozen method: 30 kAU/d Gaia DR4 all-source cones around both host components, cut-13
  literal + orbit-aware screen with a0-line columns (a0 = 9.36e-11 canonical), cleaning and
  quality gates as declared.
- Totals: cone rows 17,632,875; cut candidates 310,542; unique third stars 155,799; reliable
  47,912; reliable+bound 579; reliable+bound_fw 911. Full per-chunk table:
  `WBC12_chunk_counts.csv`.

## Funnel to novel candidates
1. reliable+bound_fw **911**.
2. Clean (host |Δπ|/max < 0.10 with π>0, θ_min > 0.1″, sep_AU ≤ 32,000, π_C > 0): **480**
   (458 Newtonian-bound). 431 fail the host parallax-consistency gate.
3. Quality (RUWE ≤ 1.2, AEN ≤ 0.5, ipd ≤ 10, matched_transits ≥ 30): **291**.
4. No Gaia DR4 NSS entry for C (acceleration / two-body / multiple-orbits / resolved-pair):
   **254** (37 NSS excluded).
5. **Novelty by Gaia id** (SUPERWIDE table4/5, Tian+2020, ER18, ER21, NESSI, Moschella+2022):
   130 of 254 already catalogued → **124** uncatalogued by id.
6. Positional WDS (5″ cone) and González-Payo+2023 (3″ cone): 4 of 124 hit → **120** remaining.
   None of the 120 are in the Chae 81,880 pair list, wave7A, or previous WBC outputs.
7. Final: **120 uncatalogued candidate companions** = **112 clean_pending_simbad**
   (Newtonian bound, `bound_ratio < 1`) + **8 framework_only** (`bound_ratio > 1` but bound under
   the a0-line `v_esc_fw`). Tables: `WBC12_final_tiered.csv` (all 291 quality rows tiered),
   `WBC12_uncatalogued120.csv`, `WBC12_framework_only8.csv`; figure `WBC12_gravity_figure.png`.

## Caveats
- SIMBAD remains unreachable (CDS down on 2026-12-17); the 120 are catalogue-vetted by Gaia id and
  positional WDS/GP only.
- No proper-motion decoy cones in this lane (frozen). WBC10's 80,000-decoy study on WBC9 found
  excess far above 3σ for both N-bound and FW-only tiers, but that establishes physical co-movers
  and does not identify which gravity law binds them.
- Boundness is projected 2-D; framework columns are reported for interpretation only and did not
  change selection. Framework-only rows are reported separately.
