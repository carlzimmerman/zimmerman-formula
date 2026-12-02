# DP10: is the G7 cone fetch's "missing sources" warning explained? (owner decision 2026-12-02d, section 1)

`b1_check.py` recomputes the base-extract sources inside the exact cones (`q1_pilot_ranges.local_in_cones`, as the
fetch does), subtracts the fetched rows, and classifies each missing source_id: source-environment child
(`source_id & 127 != 0`), crowded field (`(source_id >> 32) & 7 == 6`) or main. USABLE if none missing or all are
env/crowded; STOP (exit 4) on any main-catalogue id. `--layout-report` counts the classes in a base extract (with the
NULL-RUWE cross-check when stage A carries ruwe); `--plan-only` (no neighbours file) predicts the outcome at G6.

Written and tested 2026-12-02 on DR3 before any DR4 cone exists: `test_b1_check.out` 5/5 (classifier on planted ids;
DR3 base has no flagged id, processing codes 0 and 1 only, matching the G1 audit's DR3 numbers; the DR3 full cone fetch
reproduces its manifest's 47,781 in-cone entries and 0 missing: USABLE; planted env + crowded -> USABLE, plus a main id
-> STOP). Twin `B1_MUTATE=1` (classifier explains nothing): 3/5, exit 1. The layout masks are the audits' reading of
ESA's page; confirm them on the first DR4 rows with `--layout-report` before G8.

On the day: after G4, `--layout-report` on the DR4 stage A; after G6, `--plan-only`; after G7, with `--neighbours`,
before G8 reads the cones.
