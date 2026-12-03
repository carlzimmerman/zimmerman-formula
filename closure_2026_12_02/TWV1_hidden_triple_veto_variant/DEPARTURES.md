# TWV1 departures

- **D1 (2026-12-02).** The code commit failed silently: the output folder `out/` is git-ignored, so `git add` refused and
  the `&&` chain skipped the commit. The V0/V1 counts (no fit) were then run before the code was committed, out of
  the order in criteria Section 7. The code file was not changed between the checks run and the counts run. Outputs
  moved to `results/` (the .log files there are added with -f) and the code, checks and counts are committed together, with this note. No fit had
  been run.
- **D2 (2026-12-02, about 22:40 UTC).** The V1-V3 fits sat for over an hour at VET1's default fit gate, which opens only
  inside a release-wrapper fetch window (`dr4_release_day.sh --run` with a `fetch_extract_dr4.py` child). The
  release-day loop last ran at 14:30 UTC and no wrapper is alive, so that window will not open again. The fits were
  stopped (no fit had started) and restarted with `VET1_FIT_GATE=idle`, VET1's own mode for after the release-day
  loop: it still waits while any heavy job (build_catalog, wide_binary_pipeline, seed_sweep, nss_off_rung) is alive.
  Same for A1 and A2 fits. Nothing else changed.
- **D3 (2026-12-03, 03:15 UTC).** The A2 fetch from ESA TAP gave up: call 1 drew HTTP 429 on all 6 tries, 10 minutes apart
  (02:21-03:12 UTC; `ipd_fetch.log`). As AMENDMENT_A2 section 1 allows, the same query (same ids, same columns, same
  1,999-id calls) is sent to the ARI Heidelberg mirror (`twv1_ipd_fetch_ari.py`, which differs from the frozen script
  only in the TAP endpoint). Before the switch, a two-id test query on ARI (the base catalogue's first pair) printed
  both stars' amplitudes, 0.0552 and 0.1096, both below 0.15, so that pair passes I2. No other amplitude was seen before
  the fetch.
- **D4 (2026-12-03, 04:45 UTC).** The ARI run answered calls 1-4, then call 5 drew 502 / 503 on 6 tries (03:30-04:42
  UTC; `ipd_fetch_ari.log`); the script kept nothing. `twv1_ipd_fetch_ari.py` now stores each answered call under
  `data/parts/` and skips stored calls on a re-run. Query text, ids, columns and call size are unchanged. No amplitude
  was read from the discarded answers.
- **D5 (2026-12-03, 22:10 UTC).** The ARI fetch completed (14,832 rows, sha256 67e1a0c6...). The first A2 checks run
  stopped before any check printed: `multipeak_map` called astropy's FITS table reader with an argument it does not
  accept. The bulk files are now read with `astropy.io.fits` (same two columns, same rows). No check result, count or
  fit had been printed. Code otherwise unchanged.
