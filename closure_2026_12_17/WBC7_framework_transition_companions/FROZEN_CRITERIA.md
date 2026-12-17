# WBC7 — framework transition-regime companion sweep: FROZEN CRITERIA

Frozen 2026-12-17, before any cone fetch or screen result of this lane was computed.
Committed alone before the run.

**Lane id.** WBC1 (8,769 DR4 candidate-pair cones), WBC2 (wave7A 13,413 pairs), WBC3 (Chae
10,000-pair subset), WBC4 (Chae low-acceleration 3,804 pairs, a_N < a0), WBC5 (widened WBC1
cones), WBC6 (review/novelty checks of the clean WBC2/WBC3 candidates) exist; this lane is WBC7.

**Framework motivation (Zimmerman a0-line).** The framework interpolation is
g_obs² = g_N² + a0 g_N with a0 = 9.36e-11 m/s² (canonical footing; alt 1.13e-10). WBC4 searched
all remaining Chae pairs with pair-frame Newtonian internal acceleration below a0 (y_pair < 1).
This lane goes to the next-lowest-acceleration pairs not yet searched: the transition regime just
above a0 where the a0-line boost (1 + 1/y)^{1/4} is still large (1.19 at y=1, 1.07 at y=3,
1.02 at y=20).

**Sample (deterministic, defined before any result).** Of the 45,418 Chae pairs still unused
after WBC3 (10,000 random pairs) and WBC4 (all 3,804 with y_pair < 1), take the **10,000 pairs
with the smallest y_pair = G(M1+M2)/(s² a0)** computed from the Chae M1, M2, s. This selection
spans y_pair 1.0–21.9 (median pair separation 2.7 kAU); 10 spatially coherent HEALPix (nside 8)
chunks of 1,000 pairs (`wb7_01`–`wb7_10`). No further selection on the pairs.

**Search (identical to WBC3/WBC4).** `w3_cones.py` 30 kAU/d Gaia DR4 all-source neighbour cones
(ESA bulk repository); `wbc2_screen_fw.py`: cut-13 literal + orbit-aware third-star criteria vs
the nearer pair component, G < 22, DR4 `all_source_astrometry` reliability flags (quality_flag
0, unreliable_astrometry False), `mass_of_MG` masses, Newtonian v_rel < v_esc, plus the framework
columns y_fw, boost_fw = (1+1/y_fw)^{1/4}, v_circ_N, v_circ_fw, v_esc_fw, vtilde_N, vtilde_fw,
bound_fw.

**Candidate cleaning (declared now, applied before candidate lists are read).** Host-pair DR4
parallax consistency |Δπ|/max(πA, πB) < 0.10 with πA, πB > 0; θ_min > 0.1"; sep_AU ≤ 32,000;
π_C > 0; reliable + Newtonian bound.

**Clean (claim-grade) criteria (declared now).** In addition to cleaning: RUWE ≤ 1.2,
astrometric_excess_noise ≤ 0.5, ipd_frac_multi_peak ≤ 10, matched_transits ≥ 30; no Gaia DR4 NSS
entry for C in `nss_acceleration_astro`, `nss_two_body_orbit`, `nss_multiplicity`,
`nss_resolved_pair`; no entry within 3" in WDS, SUPERWIDE, Tian+2020, ER18, ER21, NESSI,
Moschella+2022, González-Payo+2023; no SIMBAD object within 3"; not a member of the Chae 81,880
pair list or the wave7A catalogue; not already listed in WBC1–WBC5 outputs. Anything else that
is reliable + bound + uncatalogued is reported as a **candidate** tier, not clean.

**Controls declared.** No proper-motion decoy cones are run in this lane; WBC5's decoy rate
(8.6e-5 reliable+bound false positives per cone) predicts ~0.86 chance hits in 10,000 cones, so
new rows are candidates, not discoveries. Boundness is projected (2-D velocity, projected
separation) and Newtonian; framework columns are reported for interpretation only and do not
change selection.

**Outputs.** `closure_2026_12_17/WBC7_framework_transition_companions/`:
`WBC7_all_candidates.csv`, `WBC7_clean.csv`, `WBC7_chunk_counts.csv`, `README.md`, figure.
Information only; adopts nothing; changes no gate word.
