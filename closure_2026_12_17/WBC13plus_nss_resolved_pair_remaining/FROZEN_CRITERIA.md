# WBC13+ — remaining NSS resolved-pair host database sweep: FROZEN CRITERIA

Frozen 2026-12-17, before any cone fetch or screen result of this campaign was computed. Committed
alone before the run. This campaign covers the rest of the frozen `nss_resolved_pair` host sample
after WBC9 (rows 1–10,000), WBC11 (10,001–20,000) and WBC12 (20,001–30,000).

**Host sample (deterministic).** All remaining rows of `gaiadr4.nss_resolved_pair` with
5 < parallax < 10 mas and 20 < separation_au < 5000, ordered by `bic` ascending (ties by
`source_id`), excluding the first 30,000 pairs already used by WBC9/WBC11/WBC12: rows 30,001–
221,477. Total full sample 221,477 pairs; **191,477 pairs** in this campaign. Component
astrometry from DR4 `all_source_astrometry`; `phot_g_mean_mag` from `gaiadr4.gaia_source` with
raw-`raw_g_mean_mag` fill. Pairs are split after computing centre coordinates into spatially
coherent HEALPix nside-8 chunks of 1,000 pairs (last chunk shorter), processed in waves of 20
chunks (20,000 pairs per wave, ~10 waves); each chunk gets a `wbc13_NNN` label.

**Search and criteria (identical to WBC11/WBC12, frozen here).** `w3_cones.py` 30 kAU/d Gaia DR4
all-source neighbour cones around both host components; `wbc2_screen_fw.py` cut-13 literal +
orbit-aware criteria vs the nearer component, G < 22, DR4 `all_source_astrometry` reliability
flags, `mass_of_MG` masses, Newtonian v_rel < v_esc, plus the a0-line columns (a0 = 9.36e-11 m/s²
canonical): y_fw, boost_fw, v_circ_N, v_circ_fw, v_esc_fw, vtilde_N, vtilde_fw, bound_fw, bound.

**Cleaning.** Host-pair DR4 parallax consistency |Δπ|/max(πA,πB) < 0.10 with πA, πB > 0;
θ_min > 0.1″; sep_AU ≤ 32,000; π_C > 0; reliable + bound_fw.

**Clean criteria.** RUWE ≤ 1.2, astrometric_excess_noise ≤ 0.5, ipd_frac_multi_peak ≤ 10,
matched_transits ≥ 30; no Gaia DR4 NSS entry for C (`nss_acceleration_astro`,
`nss_two_body_orbit`, `nss_multiple_orbits`, or `source_id`/`source_id_secondary` in
`nss_resolved_pair`). **Novelty by Gaia id** in SUPERWIDE table4/5 (`Gaia`), Tian+2020
(`Gaia`,`Gaia2`), ER18 (`ID1`,`ID2`), ER21 (`Source1/2`,`dr2Source1/2`), NESSI, Moschella+2022;
plus positional WDS (5″ cone) and González-Payo+2023 (3″ cone); not in the Chae 81,880 pair list
or wave7A catalogue; not in WBC1–WBC12 outputs. SIMBAD check as available (CDS unavailable on
2026-12-17). Framework-only rows (v_rel > v_esc,N but v_rel < v_esc,fw) are reported separately as
`framework_only`.

**Controls declared.** No proper-motion decoy cones in this campaign; WBC10's 80,000-decoy study
on WBC9 found excess far above 3σ for both N-bound and FW-only tiers, but that establishes
physical co-movers and does not identify which gravity law binds them. Boundness is projected
2-D, Newtonian for `bound`; framework columns are interpretation only and do not change
selection.

**Outputs.** `closure_2026_12_17/WBC13plus_nss_resolved_pair_remaining/`: per-wave chunk counts,
tiered tables, uncatalogued tables, framework-only tables, figures, README. Information only;
adopts nothing; changes no gate word.
