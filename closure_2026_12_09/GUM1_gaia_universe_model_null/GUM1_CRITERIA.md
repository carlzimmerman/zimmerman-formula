# GUM1 criteria: the frozen wide-binary estimator on Gaia's own simulated (Newtonian) sky

**THE PROBE ALREADY SHOWS THIS LANE CANNOT BE EVALUATED AS POSED (Q3 FAILS).** In the Gaia Universe Model
(GUMS, `gaiadr4.gum_mw`) the two components of a wide binary share one 3-D velocity in their proper motions. Their
relative proper motion is only the perspective of that common motion, to better than 1 m/s; the orbit appears in the
radial velocities only. The simulated source catalogue (GOG, `gaiadr4.gaia_source_simulation`) is that truth plus noise.
So the simulated sky holds no Newtonian relative motion on the sky for the estimator to read, and section 4's gate
returns NOT EVALUABLE. This draft is kept so the question, the gate and the evidence are on record. Painting orbits on by
hand is excluded: that is what the record's own mocks (EBM1-EBM4, DLC1-DLC4, DR4NZ1, DR4CS1) already do.

- **Status: FROZEN at commit, 2026-12-09 02:02 UTC.** Drafted 2026-12-09 02:01 UTC, after the probe of section 3 and before any
  estimator number on simulated data; not blind to the probe, which decides the gate of section 4. Committed alone.
  Nothing here has been run on simulated data. No estimator number on simulated data exists.
- kappa = 1/2 and 5.41 FITTED. Footings never pooled: canonical a0 9.3603e-11, alt 1.1312e-10 m/s^2. Adopts nothing;
  changes no gate word; G2 stays as it is whatever this lane reads. Information for Carl's decision only.
- **Carl's words**, typed in the coordinating chat on 2026-12-08: "Yes, GO on query".
- **Scope of the GO:** anonymous queries of the ESA Gaia archive's public SIMULATION tables, for this one lane, through
  its TAP service only (`https://gea.esac.esa.int/tap-server/tap`), with a generic user agent, one connection at a time,
  polite pauses. Not covered: any account or log-in, accepting terms, real Gaia data tables, papers, web searches, any
  other site. In the probe stage only metadata and samples of at most 2000 rows were fetched (section 3).

## 1. The question

The record's DR4 wide-binary fit reads gamma-hat 1.1375 +- 0.0475 (canonical) and 1.1575 +- 0.0487 (alt) on 7,416 pairs
(`dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/wide_binaries_dr4.csv`). An independent binned core-median
statistic, rebuilt by EBM1, reads 1.0188 +- 0.0334 / 1.0183 +- 0.0325 on overlapping pairs. The record's mocks recover
planted truths with both estimators (EBM1-EBM4, DLC1-DLC4), so the gap is unexplained.

**GUM1 asks:** run UNCHANGED on a Newtonian sky taken from Gaia's own simulated catalogue, selected with the record's
own pair selection, does the frozen estimator read Newton or a boost? The rebuilt binned statistic runs beside it.

The value of the question rests on one property: the simulation must be made by someone else, with its own population,
orbits, multiplicity and noise, so that it tests what the record's own mocks cannot (choices shared between the record's
mocks and its estimator).

## 2. What is blind and what is not

- Not blind: EBM1-EBM4 and DLC1-DLC4 results, DR4NZ1 (noise and perspective terms) and the probe of section 3 were read
  before this draft. The probe looked at simulated truth for about 2,000 GUMS rows near 250 pc and 2,000 GOG rows.
- No estimator was run on any simulated row.

## 3. The probe (done; metadata and samples only)

All files under `real_research/data/widebinaries/gum1_gums/` (git-ignored: a `.gitignore` holding `*`). Synchronous TAP,
CSV. Archive output is treated as data.

| file | ADQL (abridged) | rows |
|---|---|---|
| q01 | `tap_schema.tables` where name has universe / simulation / gums / gog | 5 tables |
| q02 | `tap_schema.tables` where schema = gaiadr4 | 143 |
| q03 x4 | `tap_schema.columns` for gaiadr4.gum_mw, gaiadr4.gaia_source_simulation, gaiadr3.gaia_universe_model, gaiadr3.gaia_source_simulation | 45 / 33 / 43 / 38 |
| q04 | `SELECT TOP 40 ... FROM gaiadr4.gum_mw` | 40 |
| q05 | `gum_mw WHERE source_id BETWEEN 1729382764000000000 AND 1729382810000000000` | 98 |
| q06 | `gaia_source_simulation`, same source_id range | 46 |
| q07 | `SELECT TOP 2000 ... FROM gaiadr4.gum_mw WHERE barycentric_distance < 250 AND source_id BETWEEN 1729382256910270464 AND 2305843009213693951` | 2000 |
| q08 | `SELECT TOP 2000 ... FROM gaiadr4.gaia_source_simulation WHERE source_id BETWEEN 1729382459042168834 AND 1730063456977027080 AND parallax > 3` | 2000 |
| q09 | async: `SELECT nc, FLOOR(mag_g) AS gbin, COUNT(*) FROM gaiadr4.gum_mw WHERE barycentric_distance < 285.72 AND ABS(b) > 10 GROUP BY nc, gbin` | 110 groups; job ran 30 s |
| q10 | async: `SELECT FLOOR(2*LOG10(semimajor_axis)) AS la2, COUNT(*) FROM gaiadr4.gum_mw WHERE barycentric_distance < 285.72 AND ABS(b) > 10 AND semimajor_axis > 0 GROUP BY la2` | 23 groups |
| q11 | `SELECT TOP 2000 ... FROM gaiadr3.gaia_universe_model WHERE barycentric_distance < 250 AND source_id BETWEEN 1729382256910270464 AND 2305843009213693951` | 2000 |
One IN-list query (474 ids against GOG) timed out on the connection and returned nothing; one async COUNT with CASE was
refused by the parser (no CASE in this service). Neither is a result.

### Q1. Tables

| table | rows (tap_schema size) | what |
|---|---|---|
| gaiadr4.gum_mw | 3,946,617,210 | GUMS Milky Way stars, true values, no errors |
| gaiadr4.gaia_source_simulation | 1,483,578,556 | GOG: observed attributes with simulated errors |
| gaiadr3.gaia_universe_model (= gaiaedr3.) | 4,378,670,080 | the earlier GUMS; q11 shows the same shared proper motion (residual <= 0.6 m/s, 27 pairs at 2-30 kAU) |
| gaiadr3.gaia_source_simulation (= gaiaedr3.) | 1,644,237,695 | the earlier GOG |
| gaiadr4.gum_galaxy / gum_qso / gum_sn | | not relevant |

GUMS columns used: source_id, source_extended_id, ra, dec, l, b, barycentric_distance (pc; no parallax column), pmra,
pmdec, radial_velocity, mag_g, mag_bp, mag_rp, mass, nc, nt, semimajor_axis (AU), eccentricity, inclination,
longitude_ascending_node, periastron_argument, periastron_date, orbit_period, has_photocenter_motion, population, a0, ag.
GOG columns: source_id, ra, dec, their errors, parallax, parallax_error, pmra, pmdec, their errors, radial_velocity and
error, phot_g/bp/rp/rvs magnitudes and fluxes, n_obs_al, n_outliers_al, teff, logg, feh, a0. GOG has **no** ruwe,
ipd_frac_multi_peak, pmra_pmdec_corr, parallax-pm correlations, bp_rp column (bp - rp can be formed), l / b, system
identifier, mass or non-single-star tables.

### Q2. Linked components

Yes. `source_extended_id` reads `*<HEALPix id>-<system number><suffix>`: suffix `+` is the system row (barycentre; its
`nc` = number of components; mass = sum of the components' masses), letters A, B, C ... are the components, a trailing V
marks a variable. Secondary components carry orbital elements (semimajor_axis, eccentricity, angles, period). The GOG
source_ids are the component source_ids (the `+` rows are not in GOG), so GOG rows link to GUMS truth by source_id.
In q07 (2,000 GUMS rows within 250 pc, one sky strip) there are 364 system rows (nc = 2: 289, 3: 43, 4: 22, 5: 10), 469
components with an orbit, 53 with a > 1 kAU, 34 with a > 2 kAU, 6 with a > 14 kAU; 24 linked component pairs have
projected separation 2-30 kAU and 3 have 14-30 kAU. So a population at 1-30 kAU exists. Its full-volume size is in Q6.

### Q3. Do the tabulated motions carry the orbit? NO, NOT IN THE PROPER MOTIONS

Test (scratch scripts, not lane code): for each linked pair (component A with each other component), take A's 3-D
velocity from its pmra, pmdec, radial_velocity and distance, project it at B's position, and compare with B's tabulated
proper motion. Separately compare the pair's raw relative tangential velocity with v_c(s) = sqrt(G M_tot / s).

| projected separation | pairs | raw relative v_t / v_c(s), median | after removing A's 3-D motion seen from B: median / max | largest residual |
|---|---|---|---|---|
| < 2 kAU | 237 | 0.0000 | 0.00000 / 0.00008 | 0.09 m/s |
| 2-30 kAU | 24 | 0.0113 | 0.00003 / 0.00185 | 0.95 m/s |
| 14-30 kAU | 3 | 0.057 | 0.00005 / 0.00006 | 0.013 m/s |

A Newtonian pair would give a median v_t / v_c(s) of order 0.5-0.8. Here the raw value is 0.01 at 2-30 kAU and is
entirely perspective (it grows with separation, and vanishes once the common motion is projected correctly). **The
components' proper motions share one space velocity.** The orbital motion appears only along the line of sight: the
median |delta RV| / v_c(s) is 0.42 at 2-30 kAU and 0.47 below 1 kAU. The positions are not consistent with the tabulated
orbits either: the 3-D separation lies inside [a(1 - e), a(1 + e)] for only 3 of the 24 pairs at 2-30 kAU (81 of 228
below 1 kAU).

GOG (q08 matched to q07 by source_id, 21 stars, small): pulls (GOG - GUMS truth) / error have mean -0.04 / +0.01 and sd
1.18 / 0.91 in pmra / pmdec, so GOG is truth plus noise. The one linked pair with both stars in q08 has a true relative
pm of 0.00005 mas/yr and a GOG relative pm of 0.37 mas/yr, 1.02 times its combined error: noise only.

### Q4. Hierarchical triples

Present. nc = 3-5 systems are 21 % of the system rows in q07. Example pattern: an inner B at tens of AU and a C at
thousands of AU about the same A. Their inner orbits do not move the photocentre in the proper motions either (the
shared-velocity result holds for every component).

### Q5. Errors in GOG

GOG carries errors. Against the frozen pipeline's DR3 error table (`wide_binary_pipeline.py` lines 200-206), GOG's
median pm error is 0.83-1.08 times the DR3 value at G = 15-18 (the pipeline's DR4 factor is 0.372) and its parallax
error is 1.5-1.6 times the DR3 value (DR4 factor 0.718); median n_obs_al 57-60. So GOG's noise is DR3-like or worse,
not DR4's (17 stars at G 15-18; small sample). DR4NZ1's noise model (each star's DR4 covariance) needs real DR4 error
columns per star, which a simulated star does not have; the pipeline's G-magnitude table with its DR4 factors could be
applied to GUMS truth instead. Neither changes Q3: noise added to a sky with no orbital proper motion is still a sky
with no orbital proper motion.

### Q6. Size of the selection volume

The record's extract floor is parallax > 3.5 mas (285.72 pc) and |b| > 10 deg (`G3_queries.adql`). In GUMS (q09) that
volume holds **6,505,996 rows**: 5,361,211 with nc = 1 (single stars and components) and 1,144,785 system rows
(nc 2: 893,049; 3: 166,586; 4: 56,778; 5: 28,372). G < 20: 5,743,831; G < 17: 3,457,946 (system rows carry the
combined magnitude). Secondary components by true semi-major axis (q10): 1-3.2 kAU 104,752; 3.2-10 kAU 69,730;
10-32 kAU 41,230; 32-100 kAU 17,407. So the wide population is large; its proper motions are the problem (Q3), not its
size. At about 175 bytes per CSV row (q07) the GUMS pull is about 1.1 GB; the GOG pull over the same 12 source_id
ranges is of the same order. 12 ranges give about 0.55 million GUMS rows per job. Whether the archive caps anonymous
async results below that was not determined (no documentation was read); the q09 / q10 aggregates over the full volume
each ran in about 30 s anonymously.

## 4. Evaluability gate (decides before any estimator number)

On the bulk pull, before the estimator runs, over every linked component pair that passes the selection of section 6 in
2-30 kAU:

- **E1 (orbital proper motion present).** After the common 3-D motion of the system row is projected out, the median
  of |relative v_t| / v_c(s) is at least 0.30. (A Newtonian thermal population gives about 0.6-0.8; a shared-velocity
  sky gives about 0.)
- **E2 (positions on the orbit).** At least 90 % of the pairs have 3-D separation inside [a(1 - e), a(1 + e)] (relative
  tolerance 1e-3).
- **E3 (wide pairs).** At least 240 selected pairs in 14-30 kAU (half the record's 484).
- **E4 (shared velocity absent).** Fewer than 10 % of pairs have a perspective-removed residual below 1 m/s.

If any of E1-E4 fails, both footings read **NOT EVALUABLE (GATE En)** and no estimator is run on simulated data.
**The probe (section 3) already fails E1, E2 and E4 on its sample.** No orbit is painted on by hand under this lane.

## 5. Tables, ADQL and caps (only if the gate could pass; not to be run while section 3's finding stands)

- GUMS: `SELECT <section 3 columns> FROM gaiadr4.gum_mw WHERE barycentric_distance < 285.72 AND ABS(b) > 10`, split into
  12 source_id ranges exactly as the record's extract (`G3_queries.adql`, same 12 boundaries), one async job at a time,
  CSV or VOTable.
- GOG: the same 12 ranges, `FROM gaiadr4.gaia_source_simulation WHERE parallax > 3.5 AND parallax / parallax_error > 5
  AND parallax_error < 2`, joined to GUMS by source_id locally.
- **Caps:** at most 24 async jobs (12 + 12), at most 3 GB (GUMS about 1.1 GB plus GOG of the same order, with margin) in all, one connection at a time, at least 30 s
  between polls and 60 s between jobs, no retry beyond 2 per job. Over a cap the pull stops and the lane reads NOT
  EVALUABLE (PULL) unless Carl widens it.

## 6. Selection: the record's own, unchanged where the columns exist

The record's chain: `prep_2026/gaia_dr4_prep/catalog_builder/build_catalog.py` (stages A-F, El-Badry pair search to
1 pc, triples and clusters, 30 shifted realisations, R_chance KDE) and the frozen cut list in
`wide_binary_pipeline.py` (FROZEN_DR4_CUTS, lines 164-182). Columns the simulation lacks and the stand-in:

| frozen cut | needs | in GOG / GUMS | stand-in |
|---|---|---|---|
| RUWE < 1.4 | ruwe | absent | none: cut skipped, stated |
| ipd_frac_multi_peak <= 2 | ipd_frac_multi_peak | absent | none: skipped |
| NSS screen | DR4 NSS tables | absent for simulated stars | none: skipped; inner companions stay in (Q4) |
| A_V < 0.5 | dust map | a0 / ag in GUMS | GUMS a0 < 0.5 |
| RV screen | both RVs | GOG RV mostly empty below G ~ 15 | applied where both exist |
| parallax S/N >= 40, consistency, G < 17, distance, |b| | yes | yes | as frozen |
| R_chance < 0.01 | crowding map, shifted realisations | buildable from GOG | built with the record's code |
| vtilde error cut | pm errors | yes (no correlations) | correlations set to 0 |
| mass | M_G cubic | yes | the pipeline's `mass_of_MG`, as the record does (not GUMS mass) |

## 7. Noise

Primary: GOG's own errors and values (its noise is DR3-like, Q5; stated as a limit). Information row: GUMS truth with
the pipeline's own G-magnitude DR4 table (`sigma_pm`, `sigma_plx`, factors 0.372 / 0.718). DR4NZ1's per-star covariance
model needs real DR4 columns and is not applicable.

## 8. Estimators

- **Ours:** `prep_2026/gaia_dr4_prep/wide_binary_pipeline.py`, sha256 7c884e0e0a4c...3007c9, unchanged, through VET1's
  child-fit path (`closure_2026_12_01/VET1_dr4_information_vetoes/vet1_rows.py`, `run_fit_on`), five columns as the
  record's CSV. Both footings, never pooled.
- **Beside it:** the binned core-median statistic as EBM1 rebuilt it (`closure_2026_12_08/EBM1_estimator_bias_planted_mocks/ebm1.py`,
  `his_stat`), with EBM1's two-seed zero point (post hoc P1) declared here in advance as the primary zero point.

## 9. Words, per footing (numeric lines fixed now)

sigma_ref = the record's sigma_fit scaled to the simulated sample size: 0.0475 sqrt(7416 / N) canonical, 0.0487
sqrt(7416 / N) alt. s = max(sigma_fit of the run, sigma_ref). Line L = max(2.5 s, 0.03). (2.5 rather than 2 because
EBM1's K1 failed a 2-sigma line on a 2.5-sigma draw and EBM1 P2 found seed scatter up to 1.8 times sigma_fit.)

| word | condition on g (ours) |
|---|---|
| ESTIMATOR READS NEWTON ON THE SIMULATED SKY | \|g - 1\| <= L |
| ESTIMATOR READS A BOOST ON A NEWTONIAN SKY | g - 1 > L |
| ESTIMATOR READS BELOW NEWTON | 1 - g > L |
| NOT EVALUABLE | gate fails, a control fails, or kappa outside the frozen window 0.95-1.05 |

Cross-word: MIMICS THE REGISTERED EXCESS if g lies in 1.0900-1.1850 (canonical) / 1.1088-1.2062 (alt). The binned
statistic gets the same three words with its bootstrap error, as information.

## 10. Controls

- **K0** before any simulated number: the code path reproduces DLC1's K1 row on the registered 7,416 pairs, 1.1375 +-
  0.0475 / 1.1575 +- 0.0488, exactly, and EBM1's K0 (his statistic on his table) to its stated tolerance.
- **Planted boost:** the selected simulated pairs with their true relative velocity multiplied by the pipeline's
  `gamma_of_y` at 1.1375 / 1.1575 must read within L of the plant. (Under section 3's finding there is no true relative
  velocity to multiply; this is why the gate comes first.)
- **MUTATE:** the planted-boost run with the plant labelled Newton must read BOOST; written to its own outputs.
- **Lean:** `GUM1.lean` re-derives every word from integer twins (x 1e4) and exits 0; `GUM1_MUTATE.lean` flips one
  inequality and exits 1.

## 11. Order of work

1. This file committed alone. 2. Code committed before any run. 3. K0. 4. Bulk query under the caps. 5. Arrival check
(sizes, sha256, row counts, column names) committed alone. 6. Gate E1-E4. 7. One run, both footings. 8. No re-run with
changed choices; a re-run after a code error is a named departure that keeps every frozen choice.

## 12. Limits

1. A simulated sky is a model, not the Galaxy. GUMS is smooth: no moving groups, no dissolving clusters, no flybys.
2. One realisation.
3. **GUMS / GOG give the components one shared proper motion (section 3).** Under that, the lane cannot test the
   estimator on a Newtonian sky; at most it could test the noise floor, which DR4NZ1 already did.
4. Several frozen cuts have no simulated column (section 6).
5. GOG's noise is DR3-like, not DR4's.
6. Whatever it reads, the result changes no gate word; G2 stays as it is. Information for Carl's decision only.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
