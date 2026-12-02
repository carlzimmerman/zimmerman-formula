# DR4G1A: what the lead session checked itself (2026-12-02)

The audit in `AUDIT.md` was run blind by an Opus 5.5 subagent. Before the findings were sent to the release-day
session, the lead re-checked the ones it relied on. No verdict about any theory. kappa = 1/2 is FITTED; footings are
never pooled. No archive query was made by the lead for this check.

## Re-checked against the files

- **B1.** `manifest_dr4.json` (sha256 d8487e52...) has `nss_masses`, `nss_multiplicity` and `optical_pair` in
  `cut12_nss.excluded` and still in `cut12_nss.diagnostic`. `fetch_nss_dr4.tables_to_fetch` subtracts `excluded` from
  the fetch list. `cut12_nss_union.run_a17` raises `KeyError` for any table of `diag_tabs` that has no entry in
  `id_files`. `fetch_nss_dr4.select_cols` always selects `solution_type`; in `vosi_tables.xml` none of the three tables
  has that column (17, 4 and 5 columns). All four statements hold as the audit says. Nothing was executed.
- **R1.** Amendment 17(a) reads as the audit quotes it: cut 12 counts the tables that carry non-single-star solution
  parameters, and a table ESA adds at release is placed by that rule and recorded in the manifest before the data are
  opened. In `vosi_tables.xml` the four `_supp` tables have a `solution_type` column and the column counts of their
  main tables (two-body orbit 114 and 114; sizes 6,888 / 37,603 / 1,153 / 5,666 rows).
- **R3.** The manifest's own `solution_types_source` says the six `nss_resolved_pair` strings come from the
  documentation and that a SELECT DISTINCT check is still to be added; `run_a17` compares the strings exactly.

## Read by the lead on ESA's primary page

`https://www.cosmos.esa.int/web/gaia/dr4-known-issues`, opened in a browser on 2026-12-02 at about 12:25 UTC (the
page was not saved; every item there is dated 2 December 2026). Paraphrased, with ESA's numbers:

- The NSS supplementary tables hold solutions, mainly for bright sources, that an error in the processing flags left
  out of the main NSS tables. These sources are not covered by the `non_single_star` flag in `all_source_flags`.
  `nss_resolved_pair_supp` lacks the 274 pairs brighter than G = 7 and instead holds 5,666 solutions, for pairs with a
  primary at 10 <= G <= 13, that changed with respect to the main table.
- About 3 million sources whose astrometry was taken from the NSS pipeline have no parallax and no proper motion in
  `gaia_source`: all 2,995,624 JerkColour solutions, 539,790 OrbitalPoorlyConstrained and 1,108 AstroSpectroSB2. The
  values are in `nss_acceleration_astro` and `nss_two_body_orbit`. Fewer than 20 high-proper-motion sources are
  unmatched in `dr3_neighbourhood` for the same reason.
- `rvs_two_body_orbit`: 638,966 rows; 51,717 have no matching final NSS solution of type Orbital or AstroSpectroSB1,
  59,646 fail a 3-sigma consistency check on period or eccentricity, 527,603 are retained in ESA's reliability sample.
- The `non_single_star` flag misses some solution types (EclipsingSpectroSB1 5,749, EclipsingSpectroSB2 429, two
  PulsationScanAngle types 64, and an estimated 619 OrbitalAlternativeMultiple sources).
- `gaia_source` still holds 118,920 source pairs closer than 120 mas.

## What follows for the chain (stated, not decided)

- The frozen base query requires `parallax > 3.5`, so the sources with missing astrometry are absent from the base
  extract. In the primary build they would be rejected by cut 12 in any case (both tables are counted). The NSS-off
  rung (steps G11 and G11S) cannot contain them, so the NSS-off entry of sigma_sys(b) is built without those stars.
  Under Amendment 15(d) no substitute quantity is chosen after release; this is a limitation to state with the result.
- Whether the supplementary tables, `rvs_two_body_orbit` and the smaller orbit tables are counted by cut 12 is a
  placement under Amendment 17(a) that belongs to the owner and must be recorded before any cut-12 id file is opened.

## Not re-checked by the lead

R4 to R7 and I1 to I7 of `AUDIT.md`, and the audit's list of tables the manifest does not mention.
