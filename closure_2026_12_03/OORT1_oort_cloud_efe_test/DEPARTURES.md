# OORT1 departures (append-only)

- **D-OORT1-01 (2026-12-03, on opening the file, before the test ran).** The JPL table gives e to 4 decimals and q to 3.
  At q >= 3 AU the rounding of e moves 1/a by up to about 2e-5 AU^-1, so the barycentric 1/a cut [-2e-4, 1e-4) is
  blurred at that level. No cut changed; the effect is one more source of sample contamination, already the main
  confounder (C_MAX = 0.40).

- **D-OORT1-02 (2026-12-04 UTC, third fetch, before any test; written by the coordinating session from the lane's
  hand-back and `FETCH_LOG.md`).** Two departures from Amendment A2 section 7, both made before the cap was checked.
  (a) The search-result page `results_original_preferred.html` has 7,612 lines by `wc -l` (web markup holding 369
  comets), above the cap of 5,000 lines per file. The count was printed at download time but not compared with the
  cap, and the file was opened: its table header, the markup of its class column and its first rows were read. A2
  says a file over a cap is not opened. (b) The plain-text export (370 lines, 77,330 bytes, within every cap) was then
  downloaded through the link on that page, although A2 says the fetch stops at a cap. Nothing was computed from
  either file: no cut, no count of kept comets, no quality branch, no V. What was seen is listed in `FETCH_LOG.md`.
  The lane stopped when the overrun was noticed. Whether the run may go ahead, and on which file, is the owner's
  question; until he answers there is no third run and no word.
