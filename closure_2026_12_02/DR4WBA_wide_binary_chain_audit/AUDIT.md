# DR4WBA: meaning audit of the DR4 wide-binary chain against ESA's DR4 documentation (2026-12-02)

Read-only audit of what the release-day chain (`dr4_push_2026_11_05/DP3_release_day/dr4_release_day.sh`, steps G3 to O16) will select and read on
DR4, checked against ESA's DR4 data model, catalogue statistics and known-issues page. It follows the names-and-wiring audit
`closure_2026_12_02/DR4G1A_g1_blind_audit/` (not repeated here). No chain script was executed, no archive query was made, no file outside this
folder was written. ESA pages were read with plain HTTP GETs; `docs_manifest.json` lists each URL, UTC time and sha256. Two small DR3 stand-in
scripts (`dr3_standin_*.py`, sockets disabled, no chain module imported, peak RSS 0.24 and 0.34 GB) wrote the `.out` files here; their numbers
are labelled "DR3 stand-in, not a DR4 result". No verdict about any theory and no statement about what DR4 will show. kappa = 1/2 is FITTED;
footings are never pooled. No frozen cut is proposed for change; where the frozen text is silent on a DR4 fact the point is put to the owner.

ESA evidence cited below, by short name:
- **DM-gs**: data model, `gaia_source` (25.1.1). **DM-asa**: `all_source_astrometry` (25.2.1). **DM-asp**: `all_source_photometry`.
  **DM-rvs**: `all_source_rvs`. **DM-sea**: `gaia_source_environment` (25.17.1). **DM-cf**: `crowded_field_source` (25.8.6).
- **ST-gs** / **ST-asa**: catalogue statistics tables 22.1 (gaia_source, 2,000,033,276 rows) and 22.3 (all_source_astrometry, 2,793,009,568 rows).
- **KI**: `https://www.cosmos.esa.int/web/gaia/dr4-known-issues`, every item dated 2 December 2026.

## BLOCKING

**B1. Step G7's own completeness check will very likely mark the DR4 all-source cone fetch "do not use it", and the wrapper does not read that
mark. Decide before G7 starts (the fetch is about 47 hours).**
- Code. `dr4_archive_fetch.run_fetch` line 526 builds `loc` = every stage-A (gaia_source extract) source inside each exact cone
  (`q1_pilot_ranges.local_in_cones`, lines 77-87). Line 543 counts those not returned by the all_source fetch; line 551 sets
  `man["usable"] = bool(lost in (None, 0))`; line 556 prints "WARNING: the fetch is missing local-extract sources; do not use it". The function
  then returns normally, so `q1_cones_dr4.py` exits 0. The wrapper (`dr4_release_day.sh` lines 212-214) checks only the exit code and marks G7
  done. Neither `dry_run_driver.py` (lines 450-467) nor DP1 / DP7 read `usable`.
- ESA. DM-asa: all_source_astrometry covers nearly all sources; "the sole exceptions are the sources only recognized in the special
  crowded-fields processing ... and the sources only recognized in the special Source Environment Analysis (SEApipe)". KI (duplicates item):
  unmatched SEAPipe and crowded-field sources "have been added to gaia_source". DM-gs (`unreliable_astrometry`): unmatched SEAPipe sources in
  gaia_source "have astrometry_origin set to gaia_source_environment and source_id = winning_source_id_astro", i.e. they carry the SEAPipe id.
  DM-sea: a SEAPipe source_id "contains a component number coded in bits 1 to 7" (parent id plus component). DM-cf: crowded-field ids have
  provenance code 6 in bits 33-35.
- So gaia_source is, by design, not a subset of all_source_astrometry on DR4. Any such source that passes the frozen G3 WHERE (parallax > 3.5,
  parallax_over_error > 5, parallax_error < 2, |b| > 10) and lies inside one of the ~98,000 cones (one per candidate component, radius 30 x parallax
  arcsec) is counted as "missing". SEAPipe children sit within a few arcseconds of their parent, and the cones are centred on bright nearby
  stars, which are SEAPipe parents. On DR3 the check could not fire this way: DR3 stand-in, not a DR4 result: 0 of 4,582,547 DR3 base rows have
  nonzero component bits, provenance codes are only 0 and 1, and the DR3 Q1 run found 0 of 47,781 in-cone extract sources missing
  (`manifest_q1_full.json`).
- Why it matters: the step either goes on silently with a fetch its own check calls unusable, or it halts after ~47 h for a decision that can be
  taken now. The prediction is offline: at G6 (`--plan-only`) `loc` is already built, and the in-cone extract rows with `(source_id & 127) != 0` or
  `(source_id >> 32) & 7 == 6` are the documented non-members. How to treat them (a documented-exception list in the completeness record, or
  the check as it stands) is a tooling decision for the owner; it does not touch a cut. Must precede G7.

**B2. Cut 13 (primary, cones-literal) can count a component's own duplicate entry in all_source_astrometry, or a spurious-source candidate next
to it, as a "co-moving third Gaia source", and the chain fetches no column that would show it. Decide before G8 reads the cones.**
- Code. The cone rows carry only `cut13_allsource.COLS` (line 30: source_id, ra, dec, parallax, parallax_error, pmra, pmdec, pmra_error,
  pmdec_error) plus G. `assemble` (lines 55-74) keys rows by source_id; `cut13._search` (lines 148-165) removes only the two rows of the pair
  itself (`sel.discard(a[i])`, `sel.discard(b[i])`), so exclusion of the pair is by source_id identity. The literal test (`cut13._run`,
  lines 193-206) flags any neighbour with dpar < 3, dmu < 5 sdmu and G < 20, with no quality condition on the neighbour.
- ESA. DM-asa `astrometric_duplicate_source_id`: "the source_id of a source which has been identified as a duplicate of the present source
  astrometrically (i.e. it is very close to another source)"; `quality_flag` bit 3: "a loser of a duplication scenario"; `duplicated_source`:
  duplicity radius 0.12 arcsec, with chains "reaching up to more than an arcsec". ST-asa: `astrometric_duplicate_source_id` is non-null for
  2,793,009,568 - 2,732,194,625 = 60,814,943 rows (2.2 %); `duplicated_source` mean 0.0218. KI: "no duplicate was intended to make it into
  gaia_source", i.e. the duplicates live in all_source_astrometry, the table cut 13 searches (Amendment 16(b)). DM-asa `spurious_class` bit 4:
  "sources falling over the spike patterns around a bright source".
- A loser entry of component X lies within 0.12 arcsec (by construction inside X's cone). If it has a 5-parameter solution and a G < 20 row in
  all_source_photometry, its parallax and proper motion are those of X itself, so it passes the 3-sigma / 5-sigma test and rejects a genuine
  pair for a reason that is not a third star. Whether losers carry 5-parameter solutions is not stated on the pages read. DR3 rehearsals could
  not show this: DR3 cones came from gaia_source DR3, which publishes no losers. Tempering fact: ST-gs and ST-asa give almost the same number of
  rows with a parallax (1,852,748,614 vs 1,854,966,522), so the all-source search adds few extra kinematic neighbours overall; the difference is
  in which rows they are.
- Direction on the velocity ratio: not known (genuine pairs are removed; which ones depends on brightness and environment). The frozen row 13
  ("no co-moving third Gaia source") is silent on a component's own duplicate entry: a question for the owner, recorded before the cones are
  read at G8. If the owner wants the effect measured, a report-only id-list query for the neighbours that caused a flag (hundreds of ids:
  `quality_flag`, `astrometric_duplicate_source_id`, `spurious_class`, `astro_pipeline`) would show it; that is a new query form and needs its own
  GO. Nothing here changes the cut.

## RECORD (write down or decide before the data are read)

**R1. On DR4, cut 7 ("RUWE < 1.4 both") rejects every star whose consolidated astrometry did not come from AGIS, whatever its AGIS RUWE.
Owner question before G8.**
- Code: `build_catalog.frozen_cuts` line 336, `(S["ruwe"][a] < 1.4) & (S["ruwe"][b] < 1.4)`; a NULL from the archive is NaN and fails the test.
  The manifest maps ruwe to `"confirmed": "base"` (gaia_source, no join; `dry_run_driver.apply_manifest_columns` line 241).
- ESA, DM-gs `ruwe`: "set to null for sources that only have a two-parameter solution, as well as sources for which the astrometry is stemming
  from gaia_source_environment, crowded_field_source, nss_two_body_orbit, nss_vim_fl, nss_multiple_orbits, and for non-Jerk solutions stemming
  from table nss_acceleration_astro". ST-gs: ruwe NULL in 240,924,025 rows, parallax NULL in 147,284,662, so about 93.6 million gaia_source rows
  have a parallax and no RUWE. DM-asa keeps an AGIS `ruwe` for the same source_id (NULL there only for 2-parameter solutions).
- Amendment 15(a) says each quantity comes from gaia_source "where DR4 carries it there. Otherwise it comes from the all_source_* table that
  carries it (... flags such as RUWE ...)". The column exists in gaia_source but is NULL by rule for these rows; whether "otherwise" applies per
  row is not settled by the text. Stars with NSS astrometry are removed by cut 12 in any case, so the live set is stars whose astrometry was
  superseded by SEAPipe or the crowded-field pipeline and that have no NSS entry. Their number can be counted offline from stage A after G4
  (finite parallax and NaN ruwe) and the G5 id files; the cut flow will attribute NSS-astrometry rejections to "RUWE<1.4 both", which runs
  before "NSS screen". Direction on the velocity ratio: not known.
- Corollary (clean, stated for the record): because cut 7 needs a finite RUWE and the base WHERE needs a parallax, every final-sample star has
  AGIS astrometry (astrometry_origin = all_source_astrometry), as on DR3. Cut 8 then reads `ipd_frac_multi_peak` with its DR3 meaning (DM-gs: it
  "is zero when the astrometry originates from any module other than AGIS", a case cut 7 has already removed).

**R2. What the NSS-off rung can contain on DR4 (G11, G11S, O12). This widens LEAD_CHECK's point and adds a DR3 comparison.**
- Beyond the ~3 million NULL-parallax NSS sources (LEAD_CHECK), the rung also cannot contain any star whose gaia_source astrometry came from an
  NSS module, because its RUWE is NULL (R1). So on DR4 no star with an astrometric NSS solution carried into gaia_source can enter the rung.
- DR3 stand-in, not a DR4 result (`dr3_standin_nss_rung.out`): of the 6,282 DR3 rung pairs, 99 carry a DR3 `non_single_star` flag and 0 of them
  carry the astrometric bit (98 stars spectroscopic, 3 eclipsing). On DR3 too the rung held no astrometric binary, because RUWE < 1.4 had
  removed them. The rung's off/on shift has therefore never measured astrometric-binary contamination; on DR4 its content is the stars
  rejected only by counted-table entries whose solution did not replace the star's gaia_source astrometry (spectroscopic, eclipsing and
  resolved-pair solutions, and since decision 2026-12-02b `rvs_two_body_orbit` and the supplementary tables).
- Two DR4-only differences inside the rung: (a) for stars whose `radial_velocity_origin` is an NSS table or `rvs_two_body_orbit`, gaia_source
  `radial_velocity` is the systemic (centre-of-mass) velocity (DM-gs `radial_velocity_origin`; `has_systemic_rv`), so cut 11 compares systemic
  velocities in the rung where DR3 compared epoch means; (b) the rung's pairs without a cone take the extract fallback (Q2), which on DR4 searches
  a different catalogue from the cones (gaia_source extract, including SEAPipe/crowded-field additions; the cones are all_source, including
  duplicates, R3 and B2). On DR3 both were gaia_source. Direction of either on sigma_sys(b): not known. To be stated with the result (O12).

**R3. "Optional tables not searched (Q10)" is true for cut 13's cones only; SEAPipe and crowded-field sources still act elsewhere in the chain.**
- ESA: KI and DM-gs say unmatched SEAPipe and crowded-field sources were added to gaia_source; KI (source environment) says the formal errors
  of SEAPipe secondary sources "cannot be trusted" (strongly correlated with the primary's, effectively underestimated).
- Those that pass the G3 WHERE are in the base extract and so enter stage B (crowding counts, `_nbr_block` lines 106-120, if G < 18), stage C/D
  (pair search and El-Badry triple cleaning, lines 135-214), stages E/F (R_chance), the Sigma_18 map (G3 query, G < 18), and the extract-based
  cut 13 (`third_star_flags`, lines 364-387) used at G10 (extract-builder) and in the G11/G11S fallback. Their underestimated errors make the
  base cut `parallax_over_error > 5` easier to pass and the stage C/D parallax test harder.
- Why it matters: the manifest's and RESULT's wording of the Q10 choice should say this, so that no reader takes "not searched" to mean "absent
  from the build". Before G8 (manifest) and in the RESULT.

**R4. Cut 12 under decision 2026-12-02b counts rows ESA itself flags as unreliable; a report-only size is available.**
- KI (rvs_two_body_orbit): 638,966 LIA rows; 51,717 have no matching final NSS solution of type Orbital or AstroSpectroSB1 and 59,646 fail
  ESA's 3-sigma period/eccentricity check; ESA supplies the CSV. KI (EclipsingSpectroSBx): 560 `nss_two_body_orbit` solutions "should have been
  excluded". Amendment 17(a): every solution type counts "with no quality threshold", so counting them is as filed.
- A pair rejected only by such a row is a genuine-pair loss if ESA is right; direction on the velocity ratio not known. The number of sample
  candidates rejected only by those rows can be reported from the G6/G8 A17 report and ESA's CSV, information only, never used to choose.
  Owner question; before the RESULT is written.

**R5. The R-statistic pair table (O12, G14) marks own-pair-exempt pairs nss = 0 although they hold a DR4 non-single-star solution.**
- Code: O12 builds the per-star file with `dp6_with_a17.py --write-per-star` (non_single_star = 0 for every star) and
  `make_pair_table.py --declare-neutral non_single_star` (line 114: `nss1 = (non_single_star != 0)`). `cfg816_r.py` docstring line 15:
  "nss1, nss2 (1 = a DR4 non-single-star solution)"; branch "NSS-screened" (lines 54, 89-90) and the CONTAMINATION-LIMITED rule (lines 149-153).
- For pairs kept by Amendment 17(b)'s own-pair exemption (ResolvedPairFixed / ResolvedPairLinear in `nss_resolved_pair`, and per decision
  2026-12-02 also `nss_resolved_pair_supp`) the table says 0 while CFG816's definition says 1. With every flag 0 the NSS-screened branch equals
  the primary sample, so the CONTAMINATION-LIMITED route through that branch cannot trigger; only the f_tail route remains. This is what D7 N5
  filed (declared neutral), but the record should state that the flag no longer means CFG816's words for the exempt pairs. Before G14 (once only).

**R6. The base extract carries no origin column, so the result cannot say which module gave a final-sample star its G or its RV.**
- G3 SELECT (`G3_queries.adql`): no `astrometry_origin`, `g_photometry_origin`, `radial_velocity_origin`, `has_systemic_rv`, winning ids.
- ESA DM-gs `g_photometry_origin`: G may come from PhotPipe, SEAPipe, crowded field, variability models including `vari_eclipsing_binary`, or
  `all_source_astrometry` IDU / on-board magnitudes when PhotPipe values are odd. KI (photometry): about 33 thousand gaia_source G values
  "cannot be trusted" and are not flagged in gaia_source. G enters cut 2, the masses (cut 10, v-tilde) and the brighter-first orientation.
- Astrometry origin is inferable (R1 corollary); G and RV origin are not. A small information-only id-list query for the final stars would
  record them; it is a new query form (owner GO). Before the RESULT.

## INFO

- **I1. Duplicates and close pairs in gaia_source (stages C/D).** `_pair_block` line 171 requires `th > 0.001` arcsec, so the ~8,000 exact-zero
  pairs (KI) never pair with each other and nothing divides by zero (`delta_mu_and_sigma` lines 65-66 handle dmu = 0; `dmu_orb` is guarded;
  `features` takes log10 of th > 0.001). Each twin does pair with a real neighbour, which then appears twice and is removed by `remove_triples`
  (lines 209-214); KI says the zero-separation twins carry crowded-field astrometry (RUWE NULL, so neither can be a final component) and DM-cf
  limits that pipeline to nine fields. The ~20,000 "superseded" pairs within 120 mas (KI) pass the stage-C test easily (dmu_orb is large at small
  th) and can remove a genuine pair through `remove_triples`. DR3 stand-in, not a DR4 result: DR3 stage C held 0 pairs closer than 0.12 arcsec
  (16,564 closer than 1 arcsec). After G4 the exact DR4 number is `(stage_C.th < 0.12).sum()`, offline. Direction: not known.
- **I2. pmra_error up to 1e10 mas/yr in gaia_source.** ST-gs: pmra_error max 1e10, mean 16.6, sd 4.02e5, which implies about three such rows. A
  base row with such an error pairs in stage C with every parallax-consistent star within 1 pc (`sdmu` huge) and would wipe pairs around it in
  `remove_triples`. Checkable offline after G3: `max(pmra_error, pmdec_error)` in the extract.
- **I3. 52 gaia_source rows have a parallax but NULL correlations.** ST-gs: `pmra_pmdec_corr`, `parallax_pmra_corr`, `parallax_pmdec_corr` NULL in
  147,284,714 rows vs parallax NULL in 147,284,662. If one reaches stage G, `vt_error_mc` line 461 `np.linalg.cholesky` raises LinAlgError
  (checked with numpy 1.26.4 on a NaN matrix): a loud stop at G6/G8, not a silent change. Odds of one in the sample are of order 1e-4.
- **I4. The 3 million NULL-parallax NSS sources and stage D.** DR3 stand-in, not a DR4 result (`dr3_standin_triples.out`): 1.5 % of the DR3 base
  (3.2 % at G < 17, parallax > 4) carried the astrometric NSS bit; removing them from DR3 stage C rescues 140 pairs from triple cleaning, 11 of
  them inside proxy cuts (|b| > 15, G < 17, parallax > 4, 2-30 kAU) out of 13,630. DR4's NULL-parallax group is roughly eight times DR3's
  astrometric set, so the DR4 number is larger. Within 30 kAU the primary cones (all_source, where these stars keep AGIS astrometry) still see
  them as third stars; between 30 kAU and 1 pc only stage D did. They are also absent from stage B counts and the Sigma_18 map.
- **I5. Meaning of the cut quantities (question 2).** parallax / parallax_over_error (cuts 3-5): the same quantity as on DR3, absolute and
  uncorrected (DM-gs), at reference epoch J2017.5; `tentative_parallax_bias` (DM-gs: "to be subtracted from parallax") is not applied, as no
  zero point was applied on DR3. ruwe (cut 7): "retained with the same name and nominal meaning as in earlier releases, though more accurately
  computed" (DM-gs), NULL as in R1; how much more sensitive 1.4 is with 66 months is not stated on the pages read. ipd_frac_multi_peak (cut 8):
  same definition, never NULL (ST-gs), zero for non-AGIS astrometry. radial_velocity (cut 11): for `radial_velocity_origin = all_source_rvs` it
  is `radial_velocity_single`, the median of epoch RVs (bright) or a combined CCF (faint), errors calibrated (DM-rvs), as on DR3 in kind; new on
  DR4: method 5 takes it from a scan-angle fit for partially resolved pairs; no single RV for assumed SB2 (cut 11 then skipped for that pair);
  faint stars outside 3700-6500 K invalidated (bit 26). For NSS / LIA origins it is systemic (R2); in the primary those stars are rejected by
  cut 12 under decision 2026-12-02b, but in the reported six-table variant A17_six_tables the LIA-only stars keep a systemic RV in cut 11.
- **I6. source_id and sky pixels (question 3).** DM-gs `source_id`: "a HEALPix index number (sky pixel) in bits 36 - 63", level 12 =
  source_id / 34359738368 (2^35); `healpix_id` is "based on the unique identifier ... encoded in the source_id"; DM-cf ids follow "the construction
  conventions of those in the main source catalogue"; DM-sea ids are the parent id plus component bits. So the G3 chunks, `GAIA_HEALPIX_INDEX(7,
  source_id)` and the cone ranges rest on documented DR4 encoding (stored values not checked). The encoded position is "approximate ... roughly
  to the nearest arcmin" at creation; the cone plan keeps its 30 arcsec margin (`q1_pilot_ranges.MARGIN_ARCSEC`).
- **I7. Neighbour G (Amendment 16(b)).** The DR4 cone spec joins `all_source_photometry.phot_g_mean_mag` (LEFT OUTER, `dr4_archive_fetch.SPECS`
  `dr4_all_source`); a neighbour without G is NaN, never flagged, and counted (`n_no_g`, `n_no_g_kin`). DM-asp: that G is PhotPipe's even where
  gaia_source replaced it for odd values (`unreliable_g`), so a few neighbour G values may be wrong. all_source rows from older cycles, IDU or
  IGSL can have another reference epoch (DM-asa `astro_pipeline`); the position offset is far below the >= 120 arcsec cone radius.
- **I8. Scale (question 6).** No quadratic step or fixed array size breaks at 1.5x: stage A ~0.75 GB (DR3 0.48 GB npz); stage C/E pair counts and
  stage B/C work grow roughly with density squared (~2.3x; DR3: 380,438 stage-C pairs, 3,285,936 chance pairs over 30 realisations, KDE on
  213,097 candidates); `orient`'s key `min*1e10 + max` is safe to ~9e8 rows. The largest new memory is the DR4 cone table at G8 / G11 / G11S:
  at the runbook's central 1.7 GB (~21 million 80-byte rows, against 3.2 million in the DR3 rehearsals), reading `cones_cut13`
  (`read_neighbour_fits`, `_table`'s concatenate and `np.unique(axis=0)`, `flags`' subset, `cut13.assemble` and a cKDTree over all rows)
  suggests a peak of roughly 8-10 GB in one process. Estimated by reading, not measured. The machine has 64 GB and 16 cores.
- **I9. `cfg816_r.py --dr4` input contract.** Column names and dtypes of `make_pair_table` output match `read_table` (lines 251-257); blank
  `drv_kms` becomes NaN as intended; the once-only slot is `cfg816_r_dr4_results.json`. With all NSS flags 0 the "NSS-screened" branch has the
  same pairs as the primary; it uses later draws of the shared RNG, so its bootstrap sigma differs by noise, which matters only if sigma_boot
  exceeds sigma_tot (at N_R ~2,100, sigma_tot ~0.075 is expected to dominate).

## Checked and found clean

- G3 WHERE on DR4: selects gaia_source rows with a parallax (the ~3 million NULL-parallax NSS rows are excluded, as LEAD_CHECK says), including
  rows whose astrometry came from SEAPipe, crowded field or NSS modules; `phot_g_mean_mag IS NOT NULL` is vacuous (0 NULLs in ST-gs).
- No step of stages A-F can divide by zero, take log of zero or break on a zero separation (I1); NaN comparisons in `frozen_cuts` reject
  (ruwe, G) or skip (RV, by design); `ipd_frac_multi_peak` is never NULL.
- Final-sample astrometry is AGIS by construction (R1 corollary), so cuts 3-8 read the DR3-type quantities for the stars that survive.
- The cone exclusion of the pair's own stars is consistent: an AGIS-astrometry component has the same source_id in gaia_source and
  all_source_astrometry (DM-gs `winning_source_id_astro`); `assemble` keeps the gaia_source row for it.
- Neighbour G comes from `all_source_photometry` as Amendment 16(b) says; no-G neighbours are counted, not dropped silently (I7).
- The source_id-to-pixel encoding is documented for DR4 (I6).
- O12 / G14: `dp6_with_a17 --write-per-star` + `make_pair_table --declare-neutral non_single_star` produce every column `cfg816_r.read_table`
  requires (make_pair_table refuses a missing key, line 84, so the per-star file must carry `non_single_star`; DP6 writes it).
- The 3-20 kAU and R_chance < 0.001 ladder entries: no DR4 fact found that changes what they select beyond the base composition already listed.
- Scale: nothing breaks at 1.5x (I8).

## Could not check

- Whether duplicate losers and spike-pattern spurious candidates in all_source_astrometry carry 5-parameter solutions and a G < 20 row (B2);
  the counts of SEAPipe / crowded-field additions in the base and inside the cones (B1); the size of R1's live set. All need stored values.
- Whether every star with an astrometric NSS solution has that solution as its gaia_source astrometry (the consolidation rules of Chapter 18,
  not read).
- The real memory peak of G8 / G11 / G11S on the DR4 cone table (I8), and that the DR4 TAP service implements `GAIA_HEALPIX_INDEX`.
- Whether DR3 published RVs for stars DR4 treats as assumed SB2, so whether cut 11's coverage differs (I5).
- Files not read line by line in this audit: `seed_sweep.py`, `join_columns.py`, `cut12_nss_union.py`, `dp3_sigma_sys.py`, `dr4_outcome_map.py`,
  DP1 `nss_off_rung.py`, DP7 / DP8 code beyond their cone loading, `dp8_sepbins.py`.
- ESA pages not read: Chapter 18 (gaia_source construction), Hernandez et al. 2026 (RUWE rescaling), the NSS chapter beyond what DR4G1A saved.

## Files here

- `AUDIT.md` (this file); `docs_manifest.json` (every network request).
- `dr3_standin_nss_rung.py` -> `dr3_standin_nss_rung.out` (R2); `dr3_standin_triples.py` -> `dr3_standin_triples.out` (I4). Both: DR3 stand-in,
  not a DR4 result; `python3 -I -B`, sockets disabled, no chain module imported, inputs already on disk.
