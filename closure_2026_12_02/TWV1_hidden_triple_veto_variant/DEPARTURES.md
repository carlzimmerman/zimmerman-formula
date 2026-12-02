# TWV1 departures

- **D1 (2026-12-02).** The code commit failed silently: the output folder `out/` is git-ignored, so `git add` refused and
  the `&&` chain skipped the commit. The V0/V1 counts (no fit) were then run before the code was committed, out of
  the order in criteria Section 7. The code file was not changed between the checks run and the counts run. Outputs
  moved to `results/` (the .log files there are added with -f) and the code, checks and counts are committed together, with this note. No fit had
  been run.
