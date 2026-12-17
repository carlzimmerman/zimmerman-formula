# WBC11 — NSS resolved-pair host hierarchy companion sweep, second block: FROZEN CRITERIA

Frozen 2026-12-17, before any cone fetch or screen result of this lane was computed.
Committed alone before the run. (Lane id WBC10 is the verification lane; this is WBC11.)

**Lane id.** WBC1–WBC9 exist; WBC10 is Claude's verification lane on the WBC9 candidates. This
lane, WBC11, is the second block of the NSS resolved-pair host technique introduced in WBC9.

**Host sample (deterministic, defined before any result).** From `gaiadr4.nss_resolved_pair`, all
rows with 5 < parallax < 10 mas (d = 100–200 pc) and 20 < separation_au < 5000, ordered by `bic`
ascending; take rows 10,001–20,000 (the first 10,000 are WBC9). The sample spans 23–788 AU
(median 284 AU). Component astrometry from DR4 `all_source_astrometry` for all 19,929 unique
sources; `phot_g_mean_mag` from `gaiadr4.gaia_source` with raw-`raw_g_mean_mag` fill for missing
values. 10 spatially coherent HEALPix nside-8 chunks of 1,000 pairs (`wb11_01`–`wb11_10`).

**Search (same as WBC9).** `w3_cones.py` 30 kAU/d Gaia DR4 all-source neighbour cones around both
host components; `wbc2_screen_fw.py` cut-13 literal + orbit-aware third-star criteria vs the nearer
component, G < 22, DR4 `all_source_astrometry` reliability flags, `mass_of_MG` masses, Newtonian
v_rel < v_esc, plus the a0-line columns (a0 = 9.36e-11 m/s² canonical): y_fw, boost_fw, v_circ_N,
v_circ_fw, v_esc_fw, vtilde_N, vtilde_fw, bound_fw.

**Candidate cleaning (declared now).** Host-pair DR4 parallax consistency |Δπ|/max(πA,πB) < 0.10
with πA, πB > 0; θ_min > 0.1″; sep_AU ≤ 32,000; π_C > 0; reliable + bound.

**Clean criteria (declared now).** In addition to cleaning: RUWE ≤ 1.2, astrometric_excess_noise
≤ 0.5, ipd_frac_multi_peak ≤ 10, matched_transits ≥ 30; no Gaia DR4 NSS entry for C (source_id in
the four NSS tables or source_id_secondary in `nss_resolved_pair`). **Novelty by Gaia id** in
SUPERWIDE (tables 4/5 `Gaia`), Tian+2020 (`Gaia`, `Gaia2`), ER18 (`ID1`, `ID2`), ER21
(`Source1/2`, `dr2Source1/2`), NESSI, Moschella+2022; plus positional checks in WDS and
González-Payo+2023 within 3″; not a member of the Chae 81,880 pair list or the wave7A catalogue;
not already in WBC1–WBC9 outputs. SIMBAD check as available (CDS was unavailable on 2026-12-17).
Framework-only rows (v_rel > v_esc,N but v_rel < v_esc,fw) are reported separately as
`framework_only`.

**Controls declared.** No proper-motion decoy cones in this lane; WBC10's decoy study on WBC9
(80,000 decoys; excess far above 3σ for both N-bound and FW-only) supports the method, but the
excess shows physical co-movers, not which gravity law binds them. Boundness is projected 2-D and
Newtonian; framework columns are reported for interpretation only and do not change selection.

**Outputs.** `closure_2026_12_17/WBC11_nss_resolved_pair_hosts_block2/`: `WBC11_chunk_counts.csv`,
`WBC11_final_tiered.csv`, `WBC11_uncatalogued.csv`, README, figures. Information only; adopts
nothing; changes no gate word.
