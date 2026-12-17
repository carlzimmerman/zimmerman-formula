# WBC9 — NSS resolved-pair host hierarchy companion sweep: FROZEN CRITERIA

Frozen 2026-12-17, before any cone fetch or screen result of this lane was computed.
Committed alone before the run.

**Lane id.** WBC1–WBC8 exist (WBC1–WBC5: Chae/wave7A wide-binary hosts; WBC7–WBC8: Chae
transition blocks). This lane, WBC9, uses a **different host class and selection technique**:
instead of wide binaries from Chae, the hosts are close resolved pairs from the Gaia DR4 NSS
catalogue, so any accepted third star is a wide outer companion to a known inner binary
(hierarchical triple architecture at 20–800 AU inner + up to 30 kAU outer separation).

**Framework motivation (Zimmerman a0-line).** g_obs² = g_N² + a0 g_N with a0 = 9.36e-11 m/s²
(canonical footing; alt 1.13e-10). Framework columns y_fw, boost_fw = (1 + 1/y_fw)^{1/4},
v_circ_N, v_circ_fw, v_esc_fw, vtilde_N, vtilde_fw, bound_fw are reported for interpretation only.

**Host sample (deterministic, defined before any result).** From `gaiadr4.nss_resolved_pair`, all
rows with 5 < parallax < 10 mas (d = 100–200 pc) and 20 < separation_au < 5000 (observed range
23–791 AU), ordered by `bic` ascending (best resolved-pair model first), take the first **10,000
pairs** (of 221,477 rows passing the cuts). Component astrometry is taken from the DR4
`all_source_astrometry` table for both `source_id` and `source_id_secondary` (all 19,923 unique
sources found); `phot_g_mean_mag` from `gaiadr4.gaia_source` (19,869 found; the 54 missing filled
from `raw_g_mean_mag` plus the median raw-minus-phot offset 0.002 mag). Pairs are ordered by
HEALPix nside-8 pixel of the pair midpoint (ra_c, dec_c from the component astrometry) and split
into 10 spatially coherent chunks of 1,000 pairs (`wb9_01`–`wb9_10`).

**Search (same transport and screen as WBC3/WBC4/WBC7/WBC8).** `w3_cones.py` 30 kAU/d Gaia DR4
all-source neighbour cones (ESA bulk repository) around both host components; `wbc2_screen_fw.py`:
cut-13 literal + orbit-aware third-star criteria vs the nearer pair component, G < 22, DR4
`all_source_astrometry` reliability flags (quality_flag 0, unreliable_astrometry False),
`mass_of_MG` masses (M_A, M_B from component G and dmean, M_C likewise), Newtonian
v_rel < v_esc, plus the framework columns.

**Candidate cleaning (declared now, applied before candidate lists are read).** Host-pair DR4
parallax consistency |Δπ|/max(πA, πB) < 0.10 with πA, πB > 0; θ_min > 0.1″; sep_AU ≤ 32,000;
π_C > 0; reliable + Newtonian bound.

**Clean (claim-grade) criteria (declared now).** In addition to cleaning: RUWE ≤ 1.2,
astrometric_excess_noise ≤ 0.5, ipd_frac_multi_peak ≤ 10, matched_transits ≥ 30; no Gaia DR4 NSS
entry for C in `nss_acceleration_astro`, `nss_two_body_orbit`, `nss_multiplicity`,
`nss_resolved_pair`; no entry within 3″ in WDS, SUPERWIDE, Tian+2020, ER18, ER21, NESSI,
Moschella+2022, González-Payo+2023; no SIMBAD object within 3″; not a member of the Chae 81,880
pair list or the wave7A catalogue; not already listed in WBC1–WBC5/WBC7/WBC8 outputs. Anything
else that is reliable + bound + uncatalogued is reported as a **candidate** tier, not clean.

**Controls declared.** No proper-motion decoy cones are run in this lane; WBC5's decoy rate
(8.6e-5 reliable+bound false positives per cone) predicts ~0.86 chance hits in 10,000 cones, so
new rows are candidates, not discoveries. Boundness is projected (2-D velocity, projected
separation) and Newtonian; framework columns are reported for interpretation only and do not
change selection.

**Outputs.** `closure_2026_12_17/WBC9_nss_resolved_pair_hosts/`:
`WBC9_all_cleaned.csv`, `WBC9_chunk_counts.csv`, `README.md`, figures.
Information only; adopts nothing; changes no gate word.
