# DR4RW1 inventory: the RUWE model recalibrated on DR4 (columns and counts only; nothing fitted)

Information only; the registered Gaia DR4 wide-binary label stays UNDECIDED on both footings; kappa = 1/2 and 5.41 FITTED;
adopts nothing. Velocity-free: no pair relative motion or anything derived from one is formed or read in this lane.

Numbers from `rw1_inventory.json` (script `rw1_inventory.py`; neighbour stage `rw1_nbr.py`; samples `rw1_samples.py`).

## 1. What the extract holds

- **250 pc extract** (`real_research/data/widebinaries/dr4_extract/`, chunk_00..11): 5,013,512 stars, **all stars in a
  volume**, not only pair candidates: parallax > 3.5 mas, parallax_over_error > 5, parallax_error < 2 mas, |b| > 10 deg,
  any G (1.5 to 23.1).
- **Shell extract** (the record's V source, `.../dr4cs1_shell/side/.../dr4_extract/`): 21,299,840 stars with parallax >
  1.75 mas and the same other conditions (manifest `manifest_dr4_bulk.json`). Its parallax > 3.5 mas subset is the 250 pc
  extract row for row: same 5,013,512 source ids, zero difference in ruwe, parallax, G and ipd_frac_multi_peak. This
  lane reads its stars from the shell extract.
- **16 columns only:** source_id, ra, dec, parallax, parallax_error, pmra, pmdec, pmra_error, pmdec_error,
  pmra_pmdec_corr, phot_g_mean_mag, bp_rp, ruwe, ipd_frac_multi_peak, radial_velocity, radial_velocity_error (stage A
  adds l, b).
- **Not on disk:**
  - astrometric_* quality columns;
  - ipd_frac_odd_win and ipd_gof_harmonic_amplitude;
  - astrometric_n_obs / visibility_periods_used / astrometric_params_solved;
  - DR4's `blended`, `unreliable_astrometry`, `quality_flag` and `duplicated_source` flags;
  - any DR3 cross-match in this extract.

  So the core can be studied against G, colour, sky position (ecliptic latitude as a scan-coverage stand-in) and distance
  only. The number of observations cannot be used.
- **Velocity columns.** pmra, pmdec and radial_velocity are present. This lane never reads them: no registered quality cut
  that the lane applies needs them.
- **Other files.**
  - `stage_B` (n_nbr) is not used. It is a neighbour count built by the record's builder; it is not read because its
    definition may involve motions.
  - `stage_C` / `stage_D` hold candidate pairs (star indices and angle only). `stage_D` (1,095,496 pairs in the shell) is
    used.
  - `stage_F` is NOT read. It holds the R statistic and a feature matrix that may contain motions.
  - `dp3_q1/q1_dr4_all_neighbours.fits` holds all-source neighbour cones (5,734,681 rows, any parallax) around 8,769 cut-13
    candidate pairs. It is not used; see section 6.

## 2. Who lacks a RUWE, and what distinguishes them (columns alone)

- **Rate.** Missing RUWE: 2,186,259 of 21,299,840 in the shell (10.3 %); 797,180 of 5,013,512 in the 250 pc extract
  (15.9 %).
- **By G.** Missing rate in the shell:

  | G range | missing rate |
  |---|---|
  | < 10 | 16.5 % |
  | 10-13 | 13.5 % |
  | 13-16 | 10.2 % |
  | 16-17 | 7.8 % |
  | 17-18 | 5.8 % |
  | 18-20 | 4.5 % |
  | 20-21 | 10.7 % |
  | > 21 | 96.7 % |

  At G < 17, missing is MORE common for brighter stars.
- **ipd_frac_multi_peak.** It reads exactly 0 for 100 % of missing-RUWE stars, against 11.2 % > 0 for the others. The
  column is a 16-bit integer with no null marker in the FITS (TFORM 'I', no TNULL). So a NULL ipd most likely reads as 0:
  **a missing-RUWE star passes an ipd <= 2 cut by construction.**
- **Parallax errors.** Missing-RUWE stars have larger parallax errors at fixed G: median ratio 1.35 (G < 10), 1.28
  (10-13), 1.14 (13-17).
- **Colour.** bp_rp is missing about as often as for the others at G < 16. It is missing more often fainter (8.7 % vs
  2.3 % at G 16-17).
- **Neighbours.** Missing rate by the separation of the nearest OTHER extract star (6,218,933 evaluable stars, G < 17,
  |b| > 14.5):

  | nearest neighbour | missing rate |
  |---|---|
  | < 2 arcsec | 34.1 % |
  | 2-4 arcsec | 6.4 % |
  | 4-10 arcsec | 7.5 % |
  | 10-30 arcsec | 7.8 % |
  | none within 30 arcsec | 7.6 % |

  A near neighbour is one cause. An isolated floor of ~7.6 % remains, which the columns on disk do not explain: these stars
  have larger errors, so possibly a non-standard or failed solution type, but `astrometric_params_solved` is not on disk.
  This is a reading from the columns, not a demonstration.
- **Pair samples.** Every U and V pair has both RUWE values present: the record removed missing-RUWE pairs upstream. Among
  the lane's candidate pairs (below), 14,378 of 94,491 have at least one missing RUWE.

## 3. The pair samples (non-velocity columns only)

- **U.** 23,524 pairs, d < 250 pc.
  - close (0.3-2 kAU): 14,899
  - wide (2-30 kAU): 8,409
  - registered: 7,416
  - smallest angle: 1.21 arcsec
- **V.** 27,418 pairs, 250-500 pc.
  - close: 10,944
  - wide: 15,360
  - registered: 13,111
  - smallest angle: 0.83 arcsec
- **Cuts already applied in U and V.** Both samples already carry RUWE < 1.4, ipd_frac_multi_peak <= 2, a present RUWE,
  |b| > 15, G < 17 and parallax S/N >= 40 for both stars.
- **How they are read.** Through `rw1_io.load_pairs`, which parses only source ids, sep_kAU, d_pc, theta_arcsec,
  ruwe_max, masses and in_registered. Angles recomputed from positions equal the CSV's to 1e-4 arcsec.
- **Candidate pairs (pre-RUWE, pre-ipd).** These are stage-D pairs after the record's non-velocity cuts.

  | cut | pairs left |
  |---|---|
  | stage D | 1,095,496 |
  | C1 \|b\| > 15 | 930,785 |
  | C2 G < 17 both | 288,224 |
  | C3 parallax S/N >= 40 both | 237,674 |
  | C4 parallax consistency | 169,634 |
  | C5 d < 500 pc and 0.3 <= s < 30 kAU | 94,491 |

  Of the 94,491: 42,018 inside 250 pc; 47,071 in the validation half. Stage D's own selection was made by the record's
  builder and may involve motions; that is membership only, and no motion is read here.

## 4. Calibration samples (counts only)

- **Base star cuts (no RUWE or ipd).** |b| > 15, G < 17, parallax S/N >= 40, parallax > 2 mas: 4,736,144 stars.
- **Isolated field stars.** Base cuts, no extract neighbour within 30 arcsec, not a stage-D candidate component, not a U/V
  component: 3,387,361 (fit half 1,693,081; validation half 1,694,280).
- **Chance alignments.** Base cuts on the evaluated star; exactly one extract neighbour within 30 arcsec; parallaxes
  differ by > 5 combined sigma and inverse parallaxes by > 25 %; not a candidate or U/V component. Counts (fit / validation)
  by angle to the neighbour:

  | angle (arcsec) | fit | validation |
  |---|---|---|
  | 0-1 | 6,937 | 6,999 |
  | 1-1.5 | 482 | 454 |
  | 1.5-2 | 440 | 405 |
  | 2-2.5 | 425 | 362 |
  | 2.5-3 | 419 | 401 |
  | 3-4 | 868 | 893 |
  | 4-6 | 2,360 | 2,292 |
  | 6-10 | 7,560 | 7,659 |
  | 10-20 | 35,805 | 36,075 |
  | 20-30 | 60,284 | 60,178 |

  **Seen at inventory:** the counts do not grow with sky area below ~4 arcsec as true chance alignments must. Per unit area,
  0-1 arcsec holds ~58 times the 20-30 arcsec density, and 1-2.5 arcsec holds ~2-3 times. Below a few arcsec the
  "inconsistent parallax" set is therefore dominated by something other than chance alignments: blend-corrupted parallaxes
  of physical close pairs, or duplicated sources. This is handled in the criteria by an area-scaling purity estimate.
- **Split.** Fit and validation halves by crc32(b"DR4RW1:" + decimal source_id) & 1, as `rw1_io.half` defines it: of the
  evaluated star for star samples, of source_id1 for pairs.

## 5. DR4's non-single-star lists on disk

- **Rows.** `nss_ids/` (source_id and solution_type only), rows per table: nss_two_body_orbit 4,326; nss_masses 4,215;
  rvs_two_body_orbit 1,445; nss_multiplicity 1,296; optical_pair 826; nss_acceleration_astro 445; nss_multiple_orbits 316;
  nss_resolved_pair 269; others < 120. Union: 6,214 ids; 4,841 in the astrometric tables.
- **Coverage.** The fetch queried 45,944 ids, but the id list itself is not on disk. Among the lane's candidate components
  the listed share is:

  | distance (pc) | listed share |
  |---|---|
  | 0-150 | 5.7 % |
  | 150-250 | 5.4 % |
  | 250-350 | 0.7 % |
  | 350-500 | 0.0 % |

  So the lists cover the 250 pc candidates only, and not every 250 pc candidate was necessarily queried. "Unlisted" is
  therefore "not listed or not queried", and a listed share is a lower bound.
- **What the lists lack.** They hold no periods or mass ratios (the tables' orbital columns were not fetched).

## 6. Not used, and why

- `dp3_q1` all-source cones. They would tell how many neighbours fainter or farther than the extract sit near a star.
  They cover the components of only 8,769 candidate pairs, not the field, so they cannot calibrate the field core. Noted as
  a limitation: "isolated" here means isolated against the extract, not against all of DR4.
- `sigma18_hpx7.fits` (sky density of parallax > 1 mas, G < 18 stars). Not used.

## 7. Compute so far

- Neighbour stage: 11 s, 1.08 GB resident.
- Sample stage: 1.83 GB resident in the final run. Two earlier runs of the same script peaked at 2.72 and 2.36 GB, above
  the lane's 2 GB cap, before the column-by-column reading was fixed.
- Inventory: 1.37 GB.
- work/ holds 0.86 GB.
