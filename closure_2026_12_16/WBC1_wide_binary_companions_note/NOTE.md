# A previously uncatalogued co-moving companion to the wide binary BD+17 3346 (Gaia DR4 4550945633151517952)

**WBC1 discovery note — draft, 2026-12-16**
Carl Zimmerman (Briar Creek Tech)

## Abstract

We searched the Gaia DR4 all-source astrometry neighbourhood cones of the 8,769 candidate wide
binaries of our DR4 build for co-moving third stars with the orbit-aware version of the third-star
screen (`cut13.third_star_orbit_aware`). Seven companions have reliable astrometry and are
physically bound to their host pairs. Six of the seven host pairs sit in the final
`wide_binaries_dr4.csv` catalogue because the registered literal cut 13 (proper-motion offset
< 5σ_μ) misses companions whose offset is >5σ (orbital motion) but still inside the orbital
bound. Six of the seven companions are already known multiple stars (WDS, SUPERWIDE, Tian et al.
2020). One — a G = 16.41 M dwarf 5.305″ (757 AU in projection) from BD+17 3346 — is not paired
with any star in the catalogues searched. We report it as a new companion of the BD+17 3346 system
(proposed component designation **BD+17 3346 C**, system name **Zimmerman 1**). The companion itself
carries a 5.9σ Gaia DR4 astrometric-acceleration solution, implying an unresolved inner companion
and making BD+17 3346 a hierarchical quadruple candidate. Gaia DR2/DR3 positions follow the same
proper motion (residuals ≤ 0.25 mas across the reference-epoch differences) and Pan-STARRS DR2
independently detects the star at the expected position; the only DR4 RVS attempt is flagged
invalid, so C has no radial velocity yet.

## 1. Where the search was made

The input is the Gaia DR4 release-day wide-binary build in this repository:

| file | sha256 (prefix) | content |
|---|---|---|
| `candidates_dr4.csv` | `9c7cbfded93dc260` | 8,769 candidate pairs = the row index of the pair_id in the cones |
| `wide_binaries_dr4.csv` | `43badf73ec687097` | 7,416 pairs = the final DR4 catalogue (`primary` build) |
| `q1_dr4_all_neighbours.fits` | `b38ba8407f8be8f7` | 5,734,681 all-source neighbour rows inside 30 kAU / d(primary) cones around both components of the 8,769 candidates (search table `gaiadr4.all_source_astrometry` + `all_source_photometry` G) |
| `stage_A_nss0.npz` | `2bc0ea726dd7da27` | per-star DR4 extract used by the build |

For every neighbour row we applied the two cut-13 criteria of
`prep_2026/gaia_dr4_prep/catalog_builder_dr4/cut13.py` relative to the nearer component,
excluded the two pair members, and required G < 20, a finite 5-parameter solution and the
orbit-aware limit

    dpar < 3 sigma   and   dmu < 0.44428 * plx^1.5 * theta^-0.5 + 2 sigma_dmu .

Running both criteria reproduces the build's numbers on the same cones: 19 pairs flagged by the
literal criterion (those are the 19 pairs removed at the "triple search" step of
`G8_primary_build.json`, cut flow 8,951 -> 8,932), 16 pairs flagged by the orbit-aware criterion
(9 shared with the literal set), 26 pairs in union, 28 candidate (pair, third-star) rows.

**The seven reliable, bound companions.** We keep candidates whose DR4 `all_source_astrometry`
row has `in_gaia_source = True`, `quality_flag = 0`, `unreliable_astrometry = False`, and whose
transverse velocity difference is below the physical escape speed at the projected separation,
v_rel = 4.74047e-3 * dmu * d < 42.1 * sqrt(M_tot / s_AU) km/s (photometric masses from the build's
`mass_of_MG` relation). Exactly seven survive (pairs 1890, 4121, 5208, 5421, 5762, 6157, 7515).
6 of the 7 host pairs are in `wide_binaries_dr4.csv` (all except 5208, removed by a later cut).

**What is already catalogued.** Cross-matching the three stars of each system against the
catalogues below leaves one system with no published companion link:

| pair_id | host (A) | G_C | sep_AC (AU) | v_rel/v_esc | status in catalogues | in final DR4 |
|---|---|---|---|---|---|---|
| 4121 | UCAC3 169-13608 (companion = BD−05 897) | 9.83 | 647 | 0.52 | WDS 04236-0534 | yes |
| 7515 | HD 129927 | 12.44 | 391 | 0.43 | WDS 14462-3058 (HD 129927B) | yes |
| 6157 | HD 31142 / HD 31130 | 8.69 | 5966 | 0.62 | WDS 04519-3414 (3 pairs); SUPERWIDE; Moschella+2022 | yes |
| 5208 | Gaia DR4 3979374168537208320 | 15.28 | 1500 | 0.25 | WDS 11372+2107; SUPERWIDE (3 pairs) | no |
| 5421 | UCAC4 475-118872 | 12.11 | 967 | 0.34 | WDS 20253+0453 | yes |
| 1890 | TYC 3483-963-1 | 15.56 | 962 | 0.18 | SUPERWIDE & Tian+2020 (all 3 pairs) | yes |
| **5762** | **BD+17 3346** | **16.41** | **757** | **0.39** | **A–B only: El-Badry & Rix 2018 (MSMS), Tian+2020; C uncatalogued** | **yes** |

(The C–host pair of pair 5208 is the one that is in WDS; for 5762 the A–B pair is the wide binary
already listed in El-Badry & Rix 2018 and Tian et al. 2020, while the C star appears in no pair in
those catalogues at all.)

## 2. The new companion: BD+17 3346 C = Gaia DR4 4550945633151517952

System: **BD+17 3346** = TYC 1556-2034-1 = TIC 44394706 = 2MASS J17491580+1736153
(ℓ = 42.373°, b = +21.422°, d ≈ 143 pc), which is the wide binary `pair_id = 5762` of
`candidates_dr4.csv` / `wide_binaries_dr4.csv` row 4827
(sep = 6.902 kAU, v_perp = 0.325 km/s, M1 = 1.432 M⊙, M2 = 0.440 M⊙, d = 142.88 pc,
R_chance = 1.31e-3, no NSS flags, RUWE 0.949 / 1.016).

### Table 1 — Gaia DR4 astrometry and photometry (ICRS, reference epoch J2017.5)

| | A = BD+17 3346 | B | C = new companion |
|---|---|---|---|
| Gaia DR4 source_id | 4550945628856274560 | 4550945560137440000 | 4550945633151517952 |
| RA (deg) | 267.3158745 | 267.3163628 | 267.3161587 |
| Dec (deg) | +17.6043077 | +17.5908824 | +17.6028591 |
| RA (sexagesimal) | 17h49m15.810s | 17h49m15.927s | 17h49m15.878s |
| Dec (sexagesimal) | +17d36m15.51s | +17d35m27.18s | +17d36m10.29s |
| G (mag) | 8.715 | 15.088 | 16.411 |
| BP−RP (mag) | 1.008 | 2.253 | 2.102 |
| parallax (mas) | 7.0069 ± 0.0083 | 6.9910 ± 0.0186 | 7.0965 ± 0.0660 |
| distance (pc) | 142.72 ± 0.17 | 143.04 ± 0.38 | 140.91 ± 1.31 |
| μ_α* (mas/yr) | 1.9614 ± 0.0033 | 2.3134 ± 0.0072 | 0.7276 ± 0.0244 |
| μ_δ (mas/yr) | 11.2606 ± 0.0041 | 10.9335 ± 0.0090 | 10.8876 ± 0.0279 |
| RUWE | 0.949 | 1.016 | 1.236 |
| ipd_frac_multi_peak | 0 | 0 | 0 |
| astrometric_excess_noise (mas) | 0.000 | 0.032 | 0.324 |
| matched_transits / vis. periods | 139 / 42 | 137 / 42 | 77 / 27 |
| radial velocity (km/s) | −9.094 ± 0.128 | −5.38 ± 2.76 | — |
| phot_variable_flag | NON_VARIABLE | VARIABLE | VARIABLE |
| astrometry_origin | all_source_astrometry | all_source_astrometry | all_source_astrometry (5p) / `gaia_source`: nss_acceleration_astro |

All astrometric values above are the DR4 `all_source_astrometry` 5-parameter solutions
(`astrometric_params = 95`) at the DR4 reference epoch J2017.5; for C the `gaia_source` pointer uses the NSS acceleration solution
(`astrometric_params = 2015`, `astrometry_origin = nss_acceleration_astro`), whose own parallax
and proper motion (7.162 ± 0.067 mas; 0.796, 10.888 mas/yr) agree with the 5-parameter row within
1σ. A and B were already 5-parameter solutions (`astrometry_origin = all_source_astrometry`,
`unreliable_astrometry = False`, `quality_flag = 0` for all three).

### Table 2 — geometry and derived quantities

| quantity | value |
|---|---|
| separation A–B | 48.360″ at PA 178.0° → 6,902 AU projected (6.90 kAU) |
| separation A–C | 5.305″ at PA 169.4° → **757 AU** projected |
| separation B–C | 43.122″ at PA 359.1° → 6,168 AU projected |
| offsets from A | B: Δα cosδ = +1.68″, Δδ = −48.33″; C: +0.98″, −5.21″ (C lies between A and B, 8.6° from the A–B line) |
| Δμ(A,C) | 1.289 mas/yr → **v_rel = 0.872 km/s** |
| Δμ(A,B) | 0.481 mas/yr → v_rel = 0.325 km/s |
| Δμ(B,C) | 1.586 mas/yr → v_rel = 1.07 km/s (relative motion of C around A, not an isolated B–C pair) |
| escape speed at 757 AU (M_tot = 2.18 M⊙) | 2.257 km/s → **v_rel/v_esc = 0.39** |
| escape speed at 6,902 AU | 0.747 km/s → v_rel(A,B)/v_esc = 0.44 |
| photometric masses | M_A = 1.432 M⊙, M_B = 0.440 M⊙, M_C = 0.304 M⊙ |
| parallax consistency (C − A) | Δπ = +0.090 ± 0.066 mas (1.35σ) |
| period estimates (Kepler, circular at projected separation) | A–C ≈ 14 kyr; outer orbit ≈ 0.39 Myr |
| hierarchy | a_out/a_in = 6,902 / 757 = 9.1 |

The configuration is a hierarchical triple: A–C is the inner pair (757 AU, P ≈ 1.4 × 10⁴ yr) and
B orbits the A–C centre of mass at ≈ 6.9 kAU (P ≈ 4 × 10⁵ yr). The outer-to-inner separation
ratio of 9.1 is comfortably above the ≈3–4 required for dynamical stability.

### Table 3 — Gaia DR4 NSS content for C (4550945633151517952)

`gaiadr4.nss_acceleration_astro` (solution type `JerkColour`, flags 0, significance 5.86σ):
acceleration_α = −0.2333 ± 0.0447 mas/yr², acceleration_δ = −0.0581 ± 0.0534 mas/yr²
(|a| = 0.240 mas/yr²), gof = 9.99, efficiency 0.735, rv_used = 0.
The gravitational pull that A (= 1.43 M⊙ at 757 AU) could produce on C is only
≈ 6.9 × 10⁻⁴ mas/yr² — a factor of ≈350 below the measured acceleration — so the acceleration is
internal to C and indicates an unresolved inner companion (hierarchical quadruple candidate).
C has no entry in `nss_resolved_pair`, `nss_two_body_orbit`, `nss_multiplicity`, `nss_masses`,
`nss_multiple_orbits`, `rv_*` or `optical_pair`.

### Table 4 — independent cross-checks of C

* **Gaia DR2 → DR3 → DR4 positional consistency.** C is present in Gaia DR2 (epoch 2015.5),
  DR3 (2016.0) and DR4 (2017.5). Propagating the DR4 proper motion across the epoch differences
  leaves position residuals of 0.17 mas (DR2→DR3), 0.02 mas (DR3→DR4) and 0.25 mas (DR2→DR4)
  (`WBC1_epoch_check.csv`), i.e. the three independent data reductions place C on one linear
  trajectory. Proper motions: DR2 (0.887 ± 0.145, 11.104 ± 0.201), DR3 (0.988 ± 0.085,
  10.934 ± 0.099), DR4 (0.728 ± 0.024, 10.888 ± 0.028) mas/yr; DR2−DR4 differences are 1.1σ,
  DR3−DR4 is 3σ in μ_α* (consistent with the DR4 acceleration solution / DR3 6-parameter
  systematics) and 0.5σ in μ_δ. Parallaxes: 6.95 ± 0.10 (DR2), 7.10 ± 0.08 (DR3),
  7.0965 ± 0.0660 (DR4) mas.
* **Pan-STARRS DR2 detection.** Pan-STARRS DR2 mean catalogue detects C
  (`objID 129122673161013986`) with 9 detections in i/z/y (mean epoch 2012.54): i = 15.75,
  z = 14.84, y = 14.36, colours consistent with an M dwarf (Gaia G − i = 0.66, BP − RP = 2.10).
  Its position agrees with the DR4 position propagated back 4.96 yr to 21 mas; PS1 mean-position
  systematics measured on A and B in the same field are 0.6 mas and 47 mas, so this is an
  independent existence/colour detection at the expected position rather than a precision
  proper-motion test (`WBC1_ps1_check.csv`). 2MASS and AllWISE list only A (the G = 8.7 star
  5.3″ away): C is blended or too faint in those surveys.
* **Radial velocity.** `gaiadr4.all_source_rvs` has a single-epoch attempt for C:
  −555.9 ± 16.1 km/s, but it is flagged invalid (`radial_velocity_single_is_valid = false`,
  `rv_single_outlier_probability = 0.92`, S/N 2.9, template T_eff = 5500 K / log g = 4.5 on an
  M dwarf); `gaia_source.radial_velocity` is null and DR3 has none. There is therefore **no valid
  RV for C** in Gaia DR4; the predicted systemic value is −9.1 km/s.
* **DR4 NSS acceleration** (Table 3) is independent evidence that C is itself a binary.

### Additional faint candidate (not claimed)

Without the G < 20 cut, the cones contain 751 unique co-moving neighbour candidates (both cut-13
criteria, G up to 22). Only 10 unique (20 rows) have reliable `all_source_astrometry`
(`in_gaia_source = True`, `quality_flag = 0`, `unreliable_astrometry = False`), and 8 of those are
bound. The eighth is a third star around pair 2747 (A/B = 1903325516118347136 /
1903325516118348160; third = 1903325477461834624; G = 20.92, BP − RP = 5.21, parallax
3.10 ± 1.23 mas, θ = 63.6″ ≈ 15.5 kAU from the pair at 244 pc, Δμ = 0.23 ± 0.40 mas/yr,
v_rel = 0.26 km/s vs v_esc = 0.35 km/s, v_rel/v_esc = 0.76; no NSS entry; no SIMBAD entry). Its
parallax is only 2.5σ and its separation is 15.5 kAU, so it is listed as a low-confidence
candidate only; its catalogue status was not checked because the VizieR mirrors were unreachable
at the time.

## 3. Chance-alignment control

* **Empirical frequency in the cones.** Across the 8,769 candidate-pair cones only 7 pairs have a
  G < 20 neighbour that passes the orbit-aware criterion, has reliable all-source astrometry and is
  physically bound. Six of the seven are independently confirmed multiple stars (WDS, SUPERWIDE,
  Tian+2020). The observed rate of any such match is therefore 7/8,769 = 0.08 %, and after removing
  the six externally confirmed systems the residual chance-alignment expectation per cone is
  ≤ 1/8,769 ≈ 0.01 %.
* **Local check in the BD+17 3346 cone.** The cone has 1,409 neighbour rows (394 unique non-member
  sources with finite astrometry). Excluding A, B and C, no source in the cone has |Δπ| < 0.3 mas
  of 7.007 mas and Δμ < 3 mas/yr of (1.961, 11.261) mas/yr — the kinematic box around A is empty
  of other stars.
* **No external identifications of C.** Catalogues checked on 2026-12-16 (VizieR via the CfA
  mirror, SIMBAD TAP via the CfA mirror, ESA Gaia TAP):
  WDS (`B/wds/wds`, radius 150″) — no entry; SUPERWIDE (Hartman+ 2020, `J/ApJS/247/66`, radius
  400″) — no entry; El-Badry, Rix & Heintz 2021 (`J/MNRAS/506/2269`) — no entry; El-Badry & Rix
  2018 (`J/MNRAS/480/4884`) — A–B only (MSMS, 6,922.9 AU); Tian et al. 2020 (`J/ApJS/246/4`) —
  A–B only (48.3596″), C appears in no pair; Chae 2023/2024 local 82k wide-binary catalogue — no
  A, B or C; NESSI (Hartman+ 2025, `J/AJ/170/91`) — no entry; Moschella+ 2022
  (`J/MNRAS/514/1071`) — no entry; González-Payo+ 2023 (`J/A+A/670/A102`) — no entry;
  Gaia DR3 NSS (`nss_two_body_orbit`, `nss_acceleration_astro`, `nss_non_linear_spectro`) — 0
  rows; Gaia DR4 `nss_resolved_pair` / `nss_multiplicity` / `nss_two_body_orbit` / `nss_masses` —
  0 rows for A, B, C; SIMBAD — only A is named (BD+17 3346 and aliases), B and C have no SIMBAD
  object within 3″.
  Pittordis & Sutherland (2023, `doi:10.5281/zenodo.7629240`) remove every system in which a star
  occurs in two or more candidate pairs ("Triple and higher systems", §2.2), so the A–C pair is
  excluded from that catalogue by construction; the Zenodo table itself returned HTTP 403 from
  this network and was not independently downloaded.
* **Radial velocity consistency (A vs B).** RV_A − RV_B = 3.71 ± 2.76 km/s (1.35σ); consistent with
  a bound pair. C has no valid DR4 RV (the single-epoch RVS attempt is flagged invalid, §2); the
  systemic velocity of the system is −9.1 km/s.

## 4. Proposed designation and falsifiable predictions

* System: **Zimmerman 1** (Zim 1); components Zim 1 A = BD+17 3346 (Gaia DR4 4550945628856274560),
  Zim 1 B = Gaia DR4 4550945560137440000, **Zim 1 C = Gaia DR4 4550945633151517952 = BD+17 3346 C**
  (the new companion).
* **Kill conditions.** (i) A Gaia DR5 (or DR4 epoch) proper motion for C that moves away from the
  bound orbit, or a radial velocity differing from −9.1 km/s by more than the escape speed at
  757 AU (≈ 1.8 km/s relative to A) once an inner-orbit model is subtracted; (ii) a parallax
  difference (C − A) significant above 3σ in the direction of a background star; (iii) any
  published catalogue entry pairing C with another star or identifying the triple before this
  note.
* **Predictions.** (i) C's radial velocity will be within a few km/s of −9.1 km/s (systemic);
  (ii) C's 5.9σ acceleration will persist and deepen in DR5, with a period/amplitude consistent
  with an unresolved companion inside the C subsystem; (iii) no other co-moving star exists in the
  30 kAU cone (already excluded down to the all-source astrometric limit); (iv) the relative
  proper motion of C with respect to A will stay near 1.29 mas/yr (≈ 13 mas of relative
  displacement over 10 yr), with no divergence beyond the bound orbit.

## 5. Provenance and reproducibility

All numbers come from the repository files and public services listed above. The scan is
reproduced by `WBC1_search.py` (in this directory) with
`python3 WBC1_search.py` (needs numpy, pandas, astropy, and the repository's
`prep_2026/gaia_dr4_prep/wide_binary_pipeline.py`); it writes `WBC1_flagged28.csv` and
`WBC1_seven_systems.csv` and prints the counts 8,769 cones / 26 flagged pairs / 7 reliable bound
companions / 6 in the final catalogue. `third_asa_flags.csv` holds the DR4
`all_source_astrometry` reliability flags for the 28 third-star candidates (queried 2026-12-16,
ESA Gaia TAP); `WBC1_epoch_check.csv` and `WBC1_ps1_check.csv` hold the DR2/DR3/DR4 positional
consistency test and the Pan-STARRS DR2 cross-check for A, B and C. The two cut-13 criteria are those of
`prep_2026/gaia_dr4_prep/catalog_builder_dr4/cut13.py`. Information only; no gate word changes.
