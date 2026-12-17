# WBC3 — Chae-sample Gaia DR4 wide-binary companion sweep (2026-12-16)

Second companion wave: 10,000-pair random subset of the **63,891 Chae wide binaries not already
covered** by our DR4 candidate cones (8,769) or the wave7A sweep (WBC2). Pairs were taken from the
local Chae 81,880 CSV with both Gaia source ids present in DR4 `all_source_astrometry` and mean
distance >= 60 pc (seed 20261217), split into 10 spatially coherent chunks of 1,000 pairs, and run
through the same bulk cone fetch (`w3_cones.py`, 30 kAU/d cones) + screen (`wbc2_screen.py`,
cut-13 literal + orbit-aware criteria, Gaia DR4 reliability flags, v_rel < v_esc).

## Counts

- 10,000 pairs, **18,043,578 cone rows**.
- cut-13 candidate rows **17,981** (17,979 unique third stars), reliable all-source **676**,
  **reliable + bound: 135 rows (134 after dropping one th_min < 0.1" duplicate-source row)**.
- host-pair DR4 parallax consistency |Δπ|/π < 10%: **122 / 134**.
- Gaia DR4 NSS: **120 / 134** candidates have an NSS entry; **104** of those are linked to A or B
  (DR4 NSS already resolves the triple); **16** are NSS entries not linked to A/B; **14** have no
  NSS entry.
- Of the 14 no-NSS candidates: 4 are in WDS/SUPERWIDE/Tian+2020; 6 sit in host pairs with
  inconsistent DR4 parallaxes (dropped); **4 are uncatalogued clean new candidates**.
- Of the 16 NSS-unlinked candidates: 9 are uncatalogued in WDS/SUPERWIDE/Tian/ER18/ER21/NESSI/
  Moschella/González-Payo but carry their own DR4 NSS entries (acceleration / two-body /
  multiplicity) — listed, not claimed.

## New clean candidates (WBC3_chae_new4.csv, all no-NSS, pair-consistent)

| chunk | pair_id | third_sid | G | θ (″) | sep (AU) | d (pc) | v_rel/v_esc | ruwe | AEN | ipd | SIMBAD |
|---|---|---|---|---|---|---|---|---|---|---|---|
| ch03 | 346 | 1683531286297878528 | 11.91 | 12.45 | 2,291 | 184.0 | 0.23 | 0.98 | 0.00 | 0 | GPM 182.275286+69.239826 |
| ch09 | 80 | 5641219336032982144 | 20.50 | 5.04 | 949 | 188.2 | 0.29 | 1.04 | 0.00 | 2 | — |
| ch09 | 567 | 5929389823190005504 | 20.41 | 11.30 | 2,037 | 180.3 | 0.49 | 1.05 | 1.53 | 0 | — |
| ch09 | 973 | 6175059719104616064 | 20.26 | 0.70 | 121 | 172.7 | 0.53 | 1.04 | 0.00 | 6 | — |

None of the four appears in the Chae 81,880 pair list or the wave7A catalogue as a member, or in
WDS / SUPERWIDE / Tian+2020 / El-Badry 2018 / El-Badry+2021 / NESSI / Moschella+2022 /
González-Payo+2023 within 300″ (SIMBAD: only the ch03-346 star has a catalogue name, GPM).

## Files

- `WBC3_chae_all134.csv` — all 134 reliable+bound candidates with pair consistency, NSS status,
  catalogue novelty flags and SIMBAD names.
- `WBC3_chae_new4.csv` — the four clean new candidates.
- `WBC3_chunk_counts.csv` — per-chunk counts.
- `WBC3_run_chunk.sh` — chunk runner; uses `../WBC2_wave7A_companion_sweep/wbc2_screen.py`.
  Set `WBC_WORK` (scratch dir with `stage_A_chae.npz`, `pairs_<chunk>.csv`) and `PY`.
- Not committed: chunk FITS, raw VizieR tables and intermediate status CSVs (scratch only). The
  pair-consistency, NSS and Chae-sample novelty steps have no saved script.
- ch09-973 (0.70 arcsec from its host, G = 20.3) is at the separation where spurious Gaia sources
  are common; treat it as the weakest of the four.

Information only; no gate word changes.

## Review note (2026-12-17)

- No frozen criteria were committed before this run, and it ran no proper-motion decoy cones.
  WBC5's decoy rate (8.6e-5 reliable+bound false positives per cone) predicts about 0.9 chance
  hits in this wave's 10,000 cones, so the uncatalogued rows are candidates, not discoveries.
- Boundness uses projected separation and on-sky velocity only (no radial velocity). DR4 parallax
  errors at ~150 pc leave the line-of-sight depth uncertain by ~0.1-0.5 pc (tens to hundreds of kAU).
