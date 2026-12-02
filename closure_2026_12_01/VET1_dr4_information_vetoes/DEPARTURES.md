# VET1 departures and implementation readings (written 2026-12-02, before any VET1 data row was fetched or read)

`FROZEN_CRITERIA.md` is not edited. No rule of it is changed here. The points below are where the code had to fill in
something the frozen text does not spell out; each is stated so the owner can overrule it before DR4 rows are printed.

- **R-a (K1 reference).** "The DR3 pipeline gamma-hat" is read as the frozen pipeline's own `--catalog` fit
  (`wide_binary_pipeline.py`, sha256 7c884e0e..., default seed) on the local DR3 build `wide_binaries_dr3.csv`, checked
  against (i) a fresh run of the pipeline itself and (ii) the stored DP3 dry-run log of the byte-identical CSV
  (`dr4_push_2026_11_05/DP3_release_day/dry_run_dr3/pipeline_dr3_extract_builder.log`). K1 is also run on the dry run's
  cones-literal DR3 CSV (the analogue of the DR4 primary's `--cut13 cones-literal`). The 1e-9 tolerance applies to
  gamma-hat as frozen; sigma_fit is printed by the pipeline to 4 decimals, so the printed-reference comparison of
  sigma_fit uses 5e-5 (gamma-hat sits on the 0.0025 grid, so its 4-decimal print is exact).
- **R-b (how the pipeline is run on subsets).** Each row writes the kept catalogue rows (same columns, same order) to a
  CSV and runs the pipeline's `main()` with `--catalog` on it in a child process; the pipeline file is loaded by path,
  not edited, and its `run_fit` is wrapped only to record the returned (gamma-hat, sigma_fit). Every row therefore
  repeats the pipeline's master MC and gate with the same seed; rows differ only by the catalogue. The bootstrap draws
  of a subset come from the same shared RNG stream at the same point but with a different sample size, which is the
  known ~0.02 jitter of the frozen estimator; it is not corrected.
- **R-c (pairs removed).** V1 and V12 count pairs removed from P; V2 counts pairs removed from V2c; V2c counts pairs
  dropped from P by the both-stars `rv_nb_transits >= 10` restriction.
- **R-d (missing stars).** A star with no row in a fetched table, or a null value, is not vetoed (V1: null is the clean
  value or does not meet a threshold; V2: section 3, "V2 cannot see them") and is not in V2c.
- **R-e (V12 without V1).** While V1 has no reading (`NEEDS OWNER`), or if the owner's reading is NOT EVALUABLE, V1
  and V12 are printed `NOT RUN` with the reason; V12 is defined through V1 and is not replaced by V2 alone.
- **R-f (no V1 column before the V1 reading).** `vet1_fetch.py` fetches V2's table only until `v1.reading` is set in
  the spec, so no V1 data row exists before the owner fixes the V1 reading (section 2: name recorded "before any data
  row of it is read").
- **R-g (duplicate rows).** If a fetched table returns more than one row for a source_id, the fetch stops without
  writing the per-star file and the owner decides; no rule for choosing among rows is invented.
- **R-h (twins).** The twins are the logic K-tests of section 6 (planted vetoed count for twin 1, planted
  one-star-vetoed pair for twin 2), run with `--skip-fits`; the twin outputs say so in their header.
- **R-j (run 1 of the DR3 checks, kept as `test_vet1_dr3_run1_K3_EOL.out`).** K3 failed in run 1 on its byte-identity
  sub-check only: the DR3 catalogue CSV has CRLF line endings and the first `write_subset` wrote LF, so the all-kept
  subset differed from the input byte for byte (the fitted gamma-hat and sigma_fit of V1 and V12 were already equal to
  P exactly). Fix: subsets are written with the catalogue's own line terminator. No tolerance or check was loosened.
- **R-k (when a fit may start).** One VET1 fit (about 4 GB) was live when the release-day wrapper started at
  12:36:56Z, so the wrapper's 2 GB guard stopped it (loop 3, exit 5; restarted by the loop, nothing lost). After that,
  `vet1_rows.py` and `test_vet1_dr3.py` check before EACH fit (re-checking every 30 s): no other heavy python job, AND
  a `dr4_release_day.sh --run` process alive with a `fetch_extract_dr4.py` python child (the guard is next checked
  10 or more minutes later). `VET1_FIT_GATE=idle` drops the second condition and is for use only once the release-day
  loop has ended for good. The gate changes timing only, never a number. The committed `test_vet1_dr3.out` came from
  the run just before the gate was added (all its fits started 12:35-12:40Z; the later ones inside the 12:37:10Z
  wrapper window); the twin outputs are logic-only and were rechecked after the edit with the same result.
- **R-i (K2).** Not run: DR3's three RV columns are not on disk and no archive query is approved (`NEEDS_GO.md`).

kappa = 1/2 FITTED; footings never pooled. VET1 has no verdict weight for any theory.
