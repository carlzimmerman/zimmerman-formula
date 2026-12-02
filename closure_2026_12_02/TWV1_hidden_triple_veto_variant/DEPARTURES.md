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
