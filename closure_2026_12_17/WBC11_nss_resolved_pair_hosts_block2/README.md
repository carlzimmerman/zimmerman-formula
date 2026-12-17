# WBC11 — NSS resolved-pair host hierarchy companions, block 2 (rows 10,001–20,000)

2026-12-17. Information only; adopts nothing; changes no gate word. Frozen criteria pushed before
the run: `db029b9789` (`FROZEN_CRITERIA.md` in this folder). Lane id WBC10 is Claude's verification
lane; this is WBC11.

## Sample and run
- Hosts: Gaia DR4 `nss_resolved_pair`, 5 < parallax < 10 mas, 20 < separation_au < 5000, ordered
  by `bic` ascending, rows 10,001–20,000 (WBC9 took rows 1–10,000; no overlap). 10,000 pairs,
  19,929 unique component sources; 10 HEALPix nside-8 chunks of 1,000 pairs.
- 30 kAU/d Gaia DR4 all-source cones around both host components; cut-13 literal + orbit-aware
  screen with the a0-line columns (`wbc2_screen_fw.py`); cleaning as frozen.
- **Deviation:** one prep TAP batch failed (400 host sources, 202 pairs) so `wb11_10` holds 798
  pairs; the missing 400 astrometry rows and 202 pairs were re-fetched and run as supplementary
  chunk `wb11_10b`. Full 10,000 pairs covered as 9x1000 + 798 + 202.
- Totals: cone rows 16,801,116; cut candidates 345,878; unique third stars 173,472; reliable
  60,504; reliable+bound 588; reliable+bound_fw 1,093. Full per-chunk table:
  `WBC11_chunk_counts.csv`. (Cut candidates are pre-dedupe component-cone hits; candidate CSV rows
  dedupe on pair_id+third_sid.)

## Funnel to novel candidates
1. reliable+bound_fw 1,093.
2. Clean (host |Δπ|/max < 0.10 with π>0, θ_min > 0.1″, sep_AU ≤ 32,000, π_C > 0): **419** (395
   Newtonian-bound). 674 rows fail host parallax consistency, concentrated in chunk 08 (188) and
   in a few inconsistent host pairs across chunks.
3. Quality (RUWE ≤ 1.2, AEN ≤ 0.5, ipd ≤ 10, matched_transits ≥ 30): **249**.
4. No Gaia DR4 NSS entry for C (acceleration/two-body/multiple-orbits/resolved-pair): **225**
   (24 NSS excluded).
5. **Novelty by Gaia id** against SUPERWIDE table4/5 (`Gaia`), Tian+2020 (`Gaia`, `Gaia2`), ER18
   (`ID1`,`ID2`), ER21 (`Source1/2`, `dr2Source1/2`), NESSI, Moschella+2022: 153 of 225 already
   catalogued → **72** uncatalogued by id. (The positional-only novelty check used in WBC9 missed
   such entries; Claude's WBC10 Gaia-id check exposed this and WBC11 uses id matching as primary.)
6. Positional WDS (5″ cone) and González-Payo+2023 (3″ cone): 29 of 72 hit → **43** remaining.
   None of the 43 are in Chae `chae_remaining_y` or wave7A, and none appear in previous WBC outputs.
7. Final: **43 uncatalogued candidate companions** = **37 clean_pending_simbad** (Newtonian bound,
   `bound_ratio < 1`) + **6 framework_only** (`bound_ratio > 1` but bound under the a0-line
   `v_esc_fw`). Tables: `WBC11_final_tiered.csv` (all 249 quality rows with tier),
   `WBC11_uncatalogued43.csv`, `WBC11_framework_only6.csv`; figure `WBC11_gravity_figure.png`
   (panel A v_rel vs sep with Newtonian and a0-line curves; panel B ṽ_N vs y against γ(y)).

## Caveats
- SIMBAD is still unreachable (CDS endpoints down on 2026-12-17); the 43 are catalogue-vetted by
  Gaia id and positional WDS/GP only, not by SIMBAD.
- No proper-motion decoy cones in this lane (frozen). WBC10's 80,000-decoy study on WBC9 found
  excess far above 3σ for both N-bound and FW-only tiers, but that establishes physical co-movers
  and does not by itself identify which gravity law binds them.
- Boundness is projected 2-D, Newtonian for the `bound` column; framework columns are reported for
  interpretation only and did not change selection.
- Framework-only rows: 1018164126852111488-type ambiguity is the general caution (a0-line admits
  co-movers with 1 < v_rel/v_esc,N < boost-adjusted escape); reported separately.
- Full pipeline candidate rows are in scratch `wbc2/out_wb11_*/`; this folder holds the frozen
  criteria, counts, tiered table and novel tables only.
