# Note, 2026-12-02: a second session started the wrapper for about seven minutes

Written by the second lead session (id 220d1844) so that `release_day.log` can be read correctly. Facts only; no
frozen file, scorer, manifest or spec was touched. kappa = 1/2 FITTED; footings never pooled; not theory closed.

## What happened (UTC)

- 11:59 to 12:01. The release-day session saved the data model into `datamodel/` and wrote `spec_dr4.json` and
  `manifest_dr4.json`.
- 12:01:01. The second session ran `dr4_release_day.sh --run`, meaning to run only the offline self-tests (R0) and
  expecting the wrapper to stop at G1 for want of the spec and manifest. It had not checked for another session.
- 12:01:02 to 12:01:21. R0 ran (the five `selftest_*.out` files). The G1 gate then found the release-day session's
  files, printed their sha256 and `git HEAD b7c8db2f29` into the log, and wrote `.done_R0`, `.done_G1`, `.done_G2`.
  The same run started G3 (`fetch_extract_dr4.py`, pid 10493).
- 12:01:38. The release-day session's loop started the wrapper (`loop_run_1.out`): "G1 already done (marker
  present)", then its own G3 fetch (pid 10953).
- About 12:08:40. The second session stopped its own wrapper and its own fetch (SIGTERM to its shell, the wrapper
  pid 10104 and the fetch pid 10493). The release-day session's loop, wrapper and fetch were not touched and were
  still running after the stop.

## What the second session's run left

- The first block of `release_day.log` (12:01:01 to 12:01:21) and the markers `.done_R0`, `.done_G1`, `.done_G2`.
  The sha256 the G1 gate logged (spec `ca3d163b...`, manifest `d8487e52...`) equal the files as they stood at
  12:08:55, so the G1 record describes the release-day session's files as written.
- Nothing in the DR4 extract folder except, possibly, `chunk_00.fits.error` (12:06, the archive's HTTP 429 page: the
  anonymous queue was full). Either fetch may have written it. No chunk file existed at 12:08:55 and the fetch
  manifest (`catalog_builder/manifest_dr4.json`) did not exist, so the stopped fetch received no data row.
- Not known: how many job submissions the stopped fetch sent before it was stopped. Any that the archive accepted
  would sit in ESA's anonymous queue; none can be listed or withdrawn from here.
- `G3_fetch_extract.out` was opened by both fetches. It was empty at 12:08:55; only the release-day session's
  process writes to it now.

## What it did not do

No data query result was read. No GO line was written. Nothing was committed. The once-only CFG825 slot is untouched.
