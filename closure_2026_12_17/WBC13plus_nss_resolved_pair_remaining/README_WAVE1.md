# WBC13+ remaining NSS resolved-pair hosts — wave 1 (wbc13_001–020)

2026-12-17/18. Information only; adopts nothing; changes no gate word. Frozen criteria:
`FROZEN_CRITERIA.md` in this folder, pushed as `2948b1629c` before any fetch.

- Hosts: chunks `wbc13_001`–`wbc13_020`, 20,000 pairs from the remaining 191,477 of the frozen
  `nss_resolved_pair` cut (5<parallax<10 mas, 20<sep_au<5000, rows 30,001+ by bic), spatially
  coherent HEALPix nside-8 chunks of 1,000 pairs. All 20 chunks ran exit 0; full 20,000 pairs.
- Totals: cone rows 22,398,231; cut candidates 788,661; unique third stars 193,713; reliable
  174,495; reliable+bound 1,243; reliable+bound_fw 1,953.
- Funnel: fw 1,953 → cleaned 891 (host |Δπ|/max<0.10, θ_min>0.1″, sep_AU≤32,000, π_C>0) →
  quality 445 → NSS-free 335 (110 NSS excluded) → Gaia-id catalogues exclude 178 → 157 →
  WDS/GP positional exclude 7 → 150 → previous-WBC overlap 1 → **149 pair rows / 148 unique
  third stars**: **133 unique clean_pending_simbad** (Newtonian bound) + **15 unique
  framework_only** (a0-line bound only). One third star (277594392159164672) appears in two
  chunks/pairs (wbc13_006-996, wbc13_007-8) and is counted once in the unique tally.
- Tables: `WBC13_wave1_chunk_counts.csv`, `WBC13_wave1_final_tiered.csv`,
  `WBC13_wave1_uncatalogued.csv`, `WBC13_wave1_framework_only.csv`.
- Caveats: no decoy cones; SIMBAD still pending; boundness 2-D Newtonian; G in stage_A from
  `raw_g_mean_mag` (median offset vs phot_g −0.0004 mag on WBC12 calibration).
