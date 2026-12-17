# WBC5 — more co-moving companions in the DR4 wide-binary cones: FROZEN CRITERIA

Frozen 2026-12-17, before any WBC5 result was computed. Committed alone.

**Lane id.** The brief named this lane "WBC2"; the ids WBC2 (wave7A sweep), WBC3 (Chae sweep) and
WBC4 (low-acceleration sweep) are already used in `closure_2026_12_16/`, so this lane is **WBC5**
(folder `closure_2026_12_17/WBC5_more_companions/`).

**Scope.** WBC1 searched the 8,769 candidate-pair cones of our DR4 build. WBC2-WBC4 searched other
pair lists (wave7A, Chae). WBC5 re-searches the SAME 8,769 cones as WBC1, widened in depth (G),
in reference star (A and B separately), and in kinematic window, and adds a decoy control and a
full novelty pass. BD+17 3346 C (Gaia DR4 4550945633151517952, WBC1, published) is never
re-claimed; any star already listed in WBC1-WBC4 output files is reported as "already in this
repository" and not counted as new.

## 1. Inputs (repo-relative, read-only)

- `real_research/data/widebinaries/dr4_extract_bulk/dp3_q1_bulk_early/q1_dr4_all_neighbours.fits`
  (5,734,681 rows; 30 kAU/d cones around both components of the 8,769 candidates)
- `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/{stage_A_nss0.npz, candidates_dr4.csv, wide_binaries_dr4.csv}`
- masses: `mass_of_MG` of `prep_2026/gaia_dr4_prep/wide_binary_pipeline.py` (M_G clipped to
  0.6-11.1, so faint stars get >= ~0.23 Msun: this makes v_esc larger, i.e. the bound test lenient
  for faint C; recorded as a caveat, not changed).
- DR4 reliability flags: ESA Gaia TAP `gaiadr4.all_source_astrometry` (in_gaia_source,
  quality_flag, unreliable_astrometry, ruwe, ipd_frac_multi_peak, astrometric_excess_noise, ...),
  queried in batches of <= 350 ids.

Definitions (as WBC1): dpar = |plx_ref - plx_C| / hypot(e_ref, e_C);
dmu and sdmu = El-Badry projected relative PM and its sigma;
orb = 0.44428 plx_ref^1.5 theta^-0.5 (mas/yr, theta in arcsec from the reference star);
v_rel = 4.74047e-3 dmu d_ref (km/s), sigma_v = 4.74047e-3 sdmu d_ref, d_ref = 1000/plx_ref;
v_esc = 42.1 sqrt(M_A + M_B + M_C [Msun] / s_AU) km/s, s_AU = theta x d_ref / 1000;
bound_ratio = v_rel / v_esc. Pair members are always excluded; all 5 astrometric values and errors
must be finite.

## 2. Selection tracks

- **T0 (WBC1 twin).** Reference = nearer component; G < 20; dpar < 3 and
  (dmu < 5 sdmu or dmu < orb + 2 sdmu). Must reproduce WBC1: 26 flagged pairs, 28 rows, and
  after reliability + bound exactly the 7 pairs 1890, 4121, 5208, 5421, 5762, 6157, 7515. If it
  does not, the lane stops and reports the discrepancy.
- **T1 (depth).** As T0 with G < 22 (WBC1 quotes 751 unique stars). Reliability flags fetched for
  every T1 star.
- **T2 (both references, physical window).** Each neighbour row is tested against A and against B
  separately (theta, parallax, PM taken from that reference); passes if, for at least one
  reference, G < 22 (finite), dpar < 3 and v_rel - 2 sigma_v < v_esc. Rows are ranked by
  bound_ratio and dpar. Reliability flags fetched for every T2 star.

## 3. Reliability (R) and grades

- **R (reliable):** in_gaia_source = True, quality_flag = 0, unreliable_astrometry = False (WBC1).
- **Bound:** bound_ratio < 1 (central value) against the reference that passes. "Marginal" =
  bound_ratio >= 1 but v_rel - 2 sigma_v < v_esc (listed, never claimed).
- **Claim-grade quality (Q):** R, plus for C: ruwe <= 1.4, ipd_frac_multi_peak <= 5,
  parallax_over_error >= 5, and C not a member of a DR4 NSS resolved pair with a star other than A/B.

## 4. Chance-alignment control (decoys)

For every cone, the whole T0/T1/T2 selection (including bound test and R) is re-run with the host
reference proper motion replaced by a decoy: true PM + Delta, Delta = a tangential velocity of
10 km/s and of 20 km/s in 4 directions (+RA, -RA, +Dec, -Dec), converted with the reference
parallax (8 decoys per cone; parallax and positions unchanged). Delta exceeds every v_esc in the
cones, so decoys cannot recover true companions. Reported: false-positive (FP) rows per cone per
track (after R and bound), and the expected number of chance matches in the real selection
= FP rate per cone x 8,769. Per-candidate: the number of decoy matches within that candidate's own
cone (all 8 decoys) is listed.

## 5. Novelty test

For every reliable, bound T0/T1/T2 companion (and the WBC1 faint candidate 1903325477461834624),
in this order:

- VizieR (CfA mirror `vizier.cfa.harvard.edu`; also try `vizier.cds.unistra.fr`): WDS `B/wds/wds`,
  SUPERWIDE `J/ApJS/247/66`, El-Badry, Rix & Heintz 2021 `J/MNRAS/506/2269`, El-Badry & Rix 2018
  `J/MNRAS/480/4884`, Tian+2020 `J/ApJS/246/4`; radius large enough to include the host pair;
  match = C's Gaia id in any row, or any catalogue star within 3" + |mu| x 17.5 yr of C's DR4
  position, or (WDS) a primary+sep/PA secondary position within that radius of C.
- SIMBAD TAP (CfA mirror; also `simbad.cds.unistra.fr`): any object within the same radius of C.
- Gaia DR4 NSS (ESA TAP): nss_resolved_pair, nss_multiplicity, nss_two_body_orbit,
  nss_acceleration_astro for A, B, C. An NSS resolved-pair or multiplicity entry linking C with A
  or B = catalogued.
- skydex.org (read only): `llms.txt` and the finding pages/data reachable on skydex.org of the
  wide-multiple findings it lists, searched for C's DR4 source id.
- Each query path is first verified on a known catalogued system (WBC1 pairs 4121 = WDS 04236-0534,
  1890 = SUPERWIDE/Tian, 5762 A-B = El-Badry & Rix 2018) and its date recorded. A lookup that errors
  or times out is recorded as FAILED, never as "no match".

## 6. What counts as what

- **New companion (claim):** T0, T1 or T2 star that is R, Q, bound (central), with no match in any
  novelty lookup, every novelty lookup having SUCCEEDED, not in WBC1-WBC4 files, AND whose own cone
  has zero decoy matches, AND with a DR2/DR3/DR4 epoch-position check consistent with the DR4
  proper motion (where DR2/DR3 detect it) and, where the field is in the Pan-STARRS footprint
  (Dec > -30 deg), a PS1 DR2 detection within 1" of the propagated position.
- **Candidate (not claimed):** passes R + bound but fails any of Q, the decoy-clean condition, a
  lookup (FAILED), the epoch/PS1 check, or is marginal.
- **Catalogued:** any novelty match.
- If nothing reaches "claim", that is the result.

Caveats to state for any claim: proximity to a bright star (blending; acceleration solutions near
bright stars can be spurious), no radial velocity, projected separation only (bound test is
necessary, not sufficient), photometric masses.
