# DR4G1A: blind audit of the release-day G1 files (2026-12-02)

Read-only names-and-wiring audit of `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/spec_dr4.json` (sha256 ca3d163b...)
and `manifest_dr4.json` (sha256 d8487e52...), checked against `datamodel/vosi_tables.xml` (sha256 60bd5b40...), the template
`prep_2026/gaia_dr4_prep/dr4_ready_1/manifest_template_dr4.json`, Amendments 15 to 17 of `PREREGISTRATION_DR4.md`, owner decision
2026-11-15b Q10, and the source text of the chain's query and join code. No network was used, no chain script was executed, no
file outside this folder was written. Mechanical checks: `g1_audit.py` (run `python3 -I -B`, sockets disabled), output `g1_audit.out`.
No verdict about any theory. kappa = 1/2 is FITTED in this record; footings are never pooled.

## BLOCKING

**B1. Cut 12's diagnostic tables cannot be fetched or loaded with this manifest, so step G6 (and G8, G10, G11, G11S, which all run
under `dp6_with_a17.py`) would stop with an error.**
- `manifest_dr4.json` `cut12_nss.excluded` now lists the three Amendment 17(c) diagnostic tables:
  `"nss_masses": "A17 diagnostic table (uncounted), as filed"`, `"nss_multiplicity": ...`, `"optical_pair": "A17: optical pairs are not
  physical multiples; diagnostic flag only, as filed"`. The template's `excluded` held only `nss_epoch_flags`. The same three remain in
  `cut12_nss.diagnostic` (`uncounted_tables`, `optical_pair_table`).
- `dr4_push_2026_11_05/DP5_dr4_fetchers/fetch_nss_dr4.py` line 46, `tabs -= set((c12.get("excluded") or {}))`, removes them from the
  fetch list, so G5 would fetch only the six counted tables (`g1_audit.out` section 4).
- `prep_2026/gaia_dr4_prep/dr4_ready_1/cut12_nss_union.py` `run_a17`, lines 204-206: `for t in diag_tabs: if t not in files: raise
  KeyError(f"no file declared for diagnostic table {t!r}")`. DP6's `a17_cut12._make_nss` calls `run_a17` with this block, so the first
  `frozen_cuts` call in G6 raises.
- Taking them out of `excluded` would not be enough. `fetch_nss_dr4.select_cols` (lines 52-53) always selects `solution_type`, and the
  XML has no `solution_type` column in `gaiadr4.nss_masses`, `gaiadr4.nss_multiplicity` or `gaiadr4.optical_pair`. Those three
  queries would fail at the archive. The same is true of the upload form `cut12_nss_union.adql_nss`, whose default
  `extra_cols=("solution_type",)` (line 152) is used for every table.
- Why it matters: Amendment 17(c) requires the diagnostic counts (components only in `nss_masses` / `nss_multiplicity`, nonzero
  `optical_pair.acceleration_flag`). With the manifest as written, the chain either fails at G6 or, if someone drops the diagnostic
  tables to make it run, skips a registered diagnostic. This is a fetcher bug plus a manifest entry, not a frozen-cut question.

## RECORD (write down before data are read, or owner questions)

**R1. The written reason for excluding the four `_supp` solution tables contradicts Amendment 17(a)'s own rule for added tables.**
- Manifest reason, identical for 14 tables: "not in Amendment 17's frozen counted list (the table is absent from the draft data model
  of 2026-06-26 that A17 read); adding it would change the frozen cut".
- Amendment 17(a), prereg line 1638: "Cut 12 counts the tables that carry non-single-star solution parameters." And line 1641: "A
  table that ESA adds or renames at release is placed by this same rule, and the placement is recorded in the fetch manifest before
  the data are opened."
- `nss_acceleration_astro_supp` (6,888 rows), `nss_two_body_orbit_supp` (37,603) and `nss_multiple_orbits_supp` (1,153) carry the
  same solution columns as their main tables (`solution_type`, `acceleration_ra`, `period`, `eccentricity`, `a_thiele_innes`,
  `semi_amplitude_primary`). ESA describes them as "supplementary sources ... that were detected as missing from the main catalogue
  table for these items". ESA's documentation tree puts them in the Non-single stars chapter (25.10.2, .7, .13 in the saved pages).
  By A17(a)'s wording these look like class (a), counted. The manifest excludes them on a reason A17 does not give.
- `nss_resolved_pair_supp` (5,666) is the same case. It is also a two-source table (it has `source_id_secondary`). A17(b)'s own-pair
  exemption names only `nss_resolved_pair`, so whether the exemption covers the `_supp` table is class (c), silent.
- `nss_masses_supp` (34,362): placed "by this same rule" as `nss_masses` ("derived from counted tables", line 1640) it is not counted,
  so the exclusion outcome agrees with A17. The written reason is still the wrong one. Whether it joins the A17(c) diagnostic is
  silent.
- Why it matters: the manifest is the pre-data record of the placement A17(a) requires. Its written reason misstates the amendment,
  and the placement of the four solution tables is the owner's decision under A17(a). I do not propose a placement.

**R2. Other DR4 tables with orbit, acceleration or spectroscopic-binary solutions: A17 is silent (class (c)); questions for the owner.**
These were found by scanning every one of the 120 gaiadr4 tables in the XML by name, description and columns (`g1_audit.out`
section 3), not only the tables the manifest names. For each, the manifest's status is given.
- `rvs_two_body_orbit` (638,966 rows; "binary solutions derived from ... the Line Integral Analysis (LIA) modules"; columns `period`,
  `eccentricity`, `semi_amplitude_primary`, `center_of_mass_velocity`). Manifest: excluded, with the R1 reason. These are
  spectroscopic-orbit solutions in the sense of frozen row 12 ("spectroscopic orbit"), but the table is not in ESA's NSS chapter.
  A17(a)'s rule sentence would count it as written. A17's opening sentence ("the DR4 non-single-star tables that ESA's draft data model
  lists") and its last bullet ("A table that ESA adds or renames") do not say whether a table outside the NSS group is in scope.
  This is the largest table at stake.
- `bh_two_body_orbit` (126), `resolved_pair_orbit` (480), `rv_constrained_single_systems` (546), `rv_constrained_multiple_systems`
  (165), `rv_combined_orbital_solutions` (163). These are performance-verification-paper tables carrying orbit or acceleration
  parameters. Manifest: excluded, R1 reason. Class (c) for the same reason as `rvs_two_body_orbit`.
- `nss_orbital_alternative_validation_criteria_k1_a0` / `_k1_a23` / `_k2_a0` (135,489 / 13,483 / 1,088). ESA: "additional statistical
  criteria which allow for advanced filtering of the ... orbital-alternative astrometric solutions". They hold `solution_type`,
  `solution_origin` and model-selection statistics, not the orbit fit itself. Whether the "orbital-alternative solutions" they describe
  are rows of the counted tables or a separate solution set is not stated in the saved evidence. Manifest: excluded, R1 reason. Class (c).
- **Not mentioned anywhere in the manifest** (A17(a) line 1641 asks for a recorded placement):
  - `nearest_stars_dynamics` (1,077; "Enhanced astrometric model parameters of stars within 10 pc"; columns `accel_ra`, `jerk_ra`,
    `model_type`, `multiplicity`). These are acceleration-type models for stars inside the sample's distance range.
  - `gaia_exoplanet_candidates` (9,595; "from astrometry, radial velocity and photometry"; column `solution_type`, described as
    "Orbital solution type"). This is a candidate list pointing at solutions.
  - `vari_compact_companion` (6,224; photometric compact-companion candidates).
  - `vari_eclipsing_binary` (2,392,500; photometric eclipse models). Outside row 12's parenthesis, but the row's "ANY" and A17's
    "every table of solutions" reading leave it open.
  - `gbms_multiples` (5,002,654; a membership list, like `nss_multiplicity`).
  - `astrometric_satellite_detections` / `_phys_model` are minor planets and are irrelevant here; they are listed only because the scan
    matched them.

**R3. The `nss_resolved_pair` solution-type strings come from documentation, not the stored data, and the G5 gate cannot tell the
difference.**
- `cut12_nss.solution_types_source`: "ESA GDR4 data model, ssec_dm_nss_resolved_pair (solution_type field description, the six
  documented types ...); a SELECT DISTINCT check is to be added at G5 when the archive queue accepts anonymous jobs".
- Amendment 17(d), line 1661: "The stored `solution_type` strings are not printed in the draft; they are recorded on release day,
  before the data are opened."
- The G5 gate, `dr4_release_day.sh` line 196, checks only that `solution_types_recorded` is non-empty, and it already is. Nothing in
  the chain enforces the SELECT DISTINCT.
- Why it matters: if a stored string differs from the documented one (case, spacing, a suffix), `run_a17` does not apply the own-pair
  exemption (line 284 compares strings exactly). A17_primary would then quietly behave like V17a. The only trace would be
  `types_seen_not_recorded` in the G6/G8 report.

**R4. The Amendment 16(b) counts are still null, and nothing in the wrapper requires them before cut-13 data are opened.**
- `cut13_third_star.counts_recorded_before_opening`: three nulls with `"_status": "PENDING: COUNT queries need the TAP job queue,
  which refused anonymous jobs (429) ...; to be filled before any cut-13 data file is opened (G7)"`.
- Amendment 16(b), line 1606, and decision 2026-11-15b Q10 ("their counts are recorded in the manifest before the data are opened, as
  Amendment 16(b) requires") ask for these counts. The manifest records whole-table sizes for `crowded_field_source` and
  `gaia_source_environment` from VOSI. Those are not the A16(b) counts (no-G rows; sources present only in those tables).
- G7 (`dr4_release_day.sh` lines 205-214) checks the GO line, the caps and the existence of `neighbours_manifest_dr4.json`. It does not
  check these keys. G8 does not check them either.
- One key is ambiguous. The template key `no_g_rows_in_all_source` corresponds to two different count queries in
  `dr4_archive_fetch.release_day_count_queries`: `all_source_rows_without_a_photometry_row` and `all_source_rows_with_NULL_G`. Which
  one (or their sum) fills the key should be written down.
- `neighbours_manifest_dr4.json` (Q10's recorded switch, which G7 requires) does not exist yet.
- The template's `_about` says "Fill every null BEFORE the data are opened". Three nulls remain while G3 (the base extract) already
  has its GO and is running. The G3 extract is not cut-13 data, so this is a sequencing note.

**R5. Row counts are table sizes from the TAP table list, not COUNT queries.**
Every `row_count`, `nss_group.row_counts`, `cut12_nss.row_counts` and the counts quoted in the exclusion reasons equal `esatapplus:size`
in `vosi_tables.xml` (all 46 match; `g1_audit.out` section 1d), and the manifest says so (`row_count_source`). None is marked pending.
Two notes:
- `cut12_nss.row_counts_note` says "cut12_nss_union overwrites this with id-file counts when the ids are fetched (G5)". Only the
  non-A17 `run()` writes `row_counts` (line 60). `run_a17` writes `a17_report`, and DP6 passes it a deep copy, so nothing is written
  back into `manifest_dr4.json`.
- A17(c)'s "per-table and per-solution_type row counts for the sample's components" will exist only in `G6_a17.json` / `G8_a17.json`.

**R6. The cut-9 variant names an A_G column, not A_V.**
- `cut9_extinction.variant_table`: "gaiadr4.gaia_source.ag / ebpminrp with extinction_origin".
- The XML describes `gaia_source.ag` as "Extinction in G band" [mag]. Frozen row 9 is A_V < 0.5.
- The variant is report-only (A16(a)), so the primary is unaffected. A16(d) itself notes that "which table carries an A_V column is not
  yet known". `ap_xp.azero_gspphot` exists ("Extinction parameter from GSP-Phot ..."). The quantity and any conversion used for the
  reported variant should be stated before it is computed.

**R7. The source_id-to-HEALPix assumption is not confirmed by the saved evidence.**
- The G3 chunks (`source_id` in [0, 12 x 2^59)), the Sigma_18 map (`GAIA_HEALPIX_INDEX(7, source_id)`) and the cut-13 range plan
  (`range_div=2**35`) all assume DR3's encoding.
- The XML describes `source_id` only as "Unique source identifier". DR4 adds a separate `healpix_id` column ("Level 12 HEALPix
  identification string") to `gaia_source` and `all_source_astrometry`.
- An id outside the G3 ranges would be silently absent from the extract. The cut-13 `--plan-only` assert catches breakage for ids in
  the gaia_source extract, but not for all_source-only ids (only `--spot-check` would). Checklist 6.4(1) already lists this as untestable
  before release. It is worth one recorded check on the day.

## INFO

- I1. `spec_dr4.json` is `{}`. Every table and column the chain's DR4 query forms use exists under its default name: G3 (13 printed
  queries), the cut-13 `dr4_all_source` cone SELECT with its LEFT OUTER JOIN, the four A16(b) count queries, the stage-G correlation
  SELECT (`build_catalog.py` lines 430-431 and the driver's copies at lines 99 and 176), and the six counted nss fetches. An empty spec
  is therefore consistent.
- I2. `columns.ruwe / ipd_frac_multi_peak / radial_velocity / radial_velocity_error` have `"confirmed": "base"`. In
  `dry_run_driver.apply_manifest_columns` (line 241) that means "use the extract's own column, no join". All four are in the G3 SELECT.
  The added key `confirmed_table` is not read by any code. The remaining nulls (`join_file`) are intended.
- I3. Documented meanings. `parallax` [mas], `pmra/pmdec` [mas/yr], `ruwe`, `ipd_frac_multi_peak` ("Percent of successful-IPD windows
  with more than one peak", short) and `phot_g_mean_mag` [mag] match the units the code assumes. DR4 `gaia_source` values are
  consolidated from several modules: `astrometry_origin`, `radial_velocity_origin` and `has_systemic_rv` ("whether the source has a
  systemic radial velocity") are new. `all_source_rvs` separates `radial_velocity_single` and `radial_velocity_sys`. The saved
  evidence does not say whether `gaia_source.radial_velocity` is the systemic value for some stars. Cut 11 reads it with its DR3
  meaning. I could not settle this offline.
- I4. `non_single_star` is absent from `gaia_source` and present in `all_source_flags` ("Flag indicating presence in the various
  Non-Single Star tables"). It is not read for DR4. Its documented definition, if found, would show which tables ESA itself treats
  as the NSS group (relevant to R1 and R2).
- I5. Keys that no code reads (record only): `primary_base`, `variant_15c_all_source_base` (their values are parenthetical
  descriptions, not paths; the driver computes the paths itself), `cut9_extinction`, `cut13_third_star`, `tables.*`. The duplicate
  block `cut12_nss.a17_filed_ab9557d58` still has the template's one-entry `excluded` and the instruction string for solution types.
  Code reads only the top-level `cut12_nss` keys.
- I6. The G10 seed sweep is launched without `--manifest` (wrapper line 229). With `"confirmed": "base"` no join is needed, so this has
  no effect today.
- I7. `real_research/data/widebinaries/dr4_extract/` holds only `.gitignore` and `chunk_00.fits.error`. There is no stale
  `AV_sfd98.npz` or correlation cache that the frozen builder would silently reuse. The SFD98 NGP/SGP maps are on disk, so
  `av_sfd98` will not return None and skip cut 9.

## Checked and clean

- Every `gaiadr4.<table>[.<column>]` string in the manifest and spec exists in the XML. The one exception is `gaiadr4.nss_epoch_flags`,
  which the manifest itself records as not in TAP; it is indeed absent from the XML.
- Template diff: no key removed and no non-null template value changed. 60 nulls filled, 7 left (4 intended `join_file` nulls, the 3
  PENDING counts of R4), 39 keys added (provenance strings, the exclusions of R1/R2/B1, `not_in_tap`, `confirmed_table`, notes).
- Cut mapping against Amendments 15 to 16 and checklist 1.3 / 6.2:
  - cuts 1-8, 10, 11, 14 and 15 read `gaiadr4.gaia_source` (A15(a));
  - cut 9 is SFD98 primary (A16(a); maps present);
  - cut 13 searches `gaiadr4.all_source_astrometry` with G from `gaiadr4.all_source_photometry` (A16(b)), with neighbour tables not
    searched and a pointer to Q10;
  - cut 12's counted list and readings A17_primary / V17a / V17b equal A17(a)-(c) table for table; the exempt types are among the
    recorded strings; the two-source tables are declared.
- `data_model.read_at_utc` equals `datamodel/fetched_utc.txt` (2026-12-02T11:59:09Z).

## Not checked, and why

- Stored values (solution_type strings, COUNT results, source_id encoding, the RV semantics of I3). These need archive queries; this
  audit used no network by rule.
- Running the chain's code (fetchers, driver, `run_a17`). These are forbidden here because they query the archive on a cache miss.
  Their behaviour is read from source lines cited above.
- The ESA documentation beyond the saved pages. The doc index lists sections I did not have, such as the gaia_source field
  descriptions and the rvs_two_body_orbit and supplementary-table pages.
- Whether `cones_cut13`'s literal criterion uses any column beyond the ten fetched. I did not trace it; the brief scoped cut 13 to
  table and column names.
