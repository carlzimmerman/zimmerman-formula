# WBC12 — NSS resolved-pair host hierarchy companions, block 3: FROZEN CRITERIA

Frozen 2026-12-17, before any cone fetch or screen result of this lane was computed. Committed alone
before the run. Lane id WBC12 (WBC10 is the verification lane; WBC11 covered rows 10,001–20,000).

**Host sample (deterministic).** From `gaiadr4.nss_resolved_pair`, all rows with 5 < parallax < 10
mas and 20 < separation_au < 5000, ordered by `bic` ascending; take rows 20,001–30,000 (WBC9 rows
1–10,000; WBC11 rows 10,001–20,000). 10,000 pairs, 19,955 unique component sources; separation 20–793 AU (median 195 AU); component astrometry from DR4 `all_source_astrometry`, `phot_g_mean_mag`
from `gaiadr4.gaia_source` with raw-`raw_g_mean_mag` fill. Ten spatially coherent HEALPix nside-8
chunks of 1,000 pairs (`wb12_01`–`wb12_10`).

**Search (same frozen method).** `w3_cones.py` 30 kAU/d Gaia DR4 all-source neighbour cones around
both host components; `wbc2_screen_fw.py` cut-13 literal + orbit-aware criteria vs the nearer
component, G < 22, DR4 `all_source_astrometry` reliability flags, `mass_of_MG` masses, Newtonian
v_rel < v_esc, plus a0-line columns (a0 = 9.36e-11 m/s² canonical): y_fw, boost_fw, v_circ_N,
v_circ_fw, v_esc_fw, vtilde_N, vtilde_fw, bound_fw, bound.

**Cleaning (declared now).** Host-pair DR4 parallax consistency |Δπ|/max(πA,πB) < 0.10 with
πA, πB > 0; θ_min > 0.1″; sep_AU ≤ 32,000; π_C > 0; reliable + bound_fw.

**Clean criteria (declared now).** In addition to cleaning: RUWE ≤ 1.2, astrometric_excess_noise
≤ 0.5, ipd_frac_multi_peak ≤ 10, matched_transits ≥ 30; no Gaia DR4 NSS entry for C (source_id in
`nss_acceleration_astro`, `nss_two_body_orbit`, `nss_multiple_orbits`, or `source_id`/
`source_id_secondary` in `nss_resolved_pair`). **Novelty by Gaia id** in SUPERWIDE table4/5
(`Gaia`), Tian+2020 (`Gaia`,`Gaia2`), ER18 (`ID1`,`ID2`), ER21 (`Source1/2`,`dr2Source1/2`), NESSI,
Moschella+2022; plus positional checks in WDS (5″ cone) and González-Payo+2023 (3″ cone); not a
member of the Chae 81,880 pair list or wave7A catalogue; not already in WBC1–WBC11 outputs.
SIMBAD check as available (CDS unavailable on 2026-12-17). Framework-only rows (v_rel > v_esc,N
but v_rel < v_esc,fw) are reported separately as `framework_only`.

**Controls declared.** No proper-motion decoy cones in this lane; WBC10's 80,000-decoy study on
WBC9 found excess far above 3σ for both N-bound and FW-only tiers, but the excess shows physical
co-movers, not which gravity law binds them. Boundness is projected 2-D, Newtonian for `bound`;
framework columns are reported for interpretation only and do not change selection.

**Outputs.** `closure_2026_12_17/WBC12_nss_resolved_pair_hosts_block3/`: `WBC12_chunk_counts.csv`,
`WBC12_final_tiered.csv`, `WBC12_uncatalogued.csv`, `WBC12_gravity_figure.png`, README. Information
only; adopts nothing; changes no gate word.
