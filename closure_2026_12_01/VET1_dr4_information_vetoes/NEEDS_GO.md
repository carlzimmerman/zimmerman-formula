# VET1 K2: needs an owner GO before it can run (no query has been sent)

Written 2026-12-02. Check K2 of `FROZEN_CRITERIA.md` section 6 runs V2 on DR3 with DR3's own `rv_nb_transits`,
`rv_renormalised_gof` and `rv_chisq_pvalue`. These three columns are **not on disk**: the local DR3 build
(`real_research/data/widebinaries/dr3_extract/`: `stage_A.npz` keys and the `chunk_*.fits` columns) carries
`radial_velocity` and `radial_velocity_error` only, and the El-Badry catalogue (`all_columns_catalog.fits.gz`) carries
DR2-era RV columns only. No archive query of any kind is approved for this lane, so none was sent. K2 is **not run**.

## What the owner would approve

- One archive (Gaia TAP, anonymous, synchronous) query set against **`gaiadr3.gaia_source`**, columns `source_id`,
  `rv_nb_transits`, `rv_renormalised_gof`, `rv_chisq_pvalue`, for the stars of the local DR3 catalogue
  `wide_binaries_dr3.csv` (sha256 6fff64d964ebaa72..., 6,210 pairs).
- **12,420 distinct source_ids**, in **25 queries** of at most 500 ids, of the form

  `SELECT t.source_id, t.rv_nb_transits, t.rv_renormalised_gof, t.rv_chisq_pvalue FROM gaiadr3.gaia_source AS t WHERE t.source_id IN (<= 500 ids)`

  The exact 25 query texts are in `k2_dr3_queries.adql` (262,416 bytes, sha256 bd46f0ba3465f063...; ids in the
  catalogue's first-appearance order, 500 per query).
- Expected return: at most 12,420 rows (one per source_id in `gaia_source`), ~2.5 MB as VOTable at a generous 200 B/row;
  ~262 kB of ADQL sent in total.
- Data are DR3 (public since 2022); the run is a code-path test labelled NON-SCORING, never a result.

## How it would run

1. The owner says yes in chat; the session writes a line beginning `GO VET1 DR3` into
   `dr4_push_2026_11_05/DP3_release_day/OWNER_APPROVAL_DR4.md` (a `GO VET1 DR3` line does not open the DR4 fetch).
2. `python3 -B closure_2026_12_01/VET1_dr4_information_vetoes/vet1_fetch.py --catalog real_research/data/widebinaries/dr3_extract/wide_binaries_dr3.csv --spec closure_2026_12_01/VET1_dr4_information_vetoes/vet1_spec_dr3.json --out-dir <outside the repo> --owner-go-recorded "<GO line>"`
3. `python3 -B closure_2026_12_01/VET1_dr4_information_vetoes/vet1_rows.py --catalog real_research/data/widebinaries/dr3_extract/wide_binaries_dr3.csv --columns <out>/vet1_columns_dr3.csv --spec closure_2026_12_01/VET1_dr4_information_vetoes/vet1_spec_dr3.json --work-dir <scratch> --label "K2 DR3 NON-SCORING" --json-out <...>`
   (rows P, V2c, V2; V1 / V12 print NOT RUN, the criteria give V1 no DR3 counterpart).

Until K2 has run, FROZEN_CRITERIA section 6 is not satisfied ("If K1-K3 fail ... the word is NOT READY").

kappa = 1/2 FITTED; footings never pooled. VET1 has no verdict weight for any theory.
