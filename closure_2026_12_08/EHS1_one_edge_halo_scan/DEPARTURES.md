# EHS1 departures

## D1 (committed alone, after the run stopped, before its MUTATE number was read)

The single run (`run_ehs1.txt`) completed K0, the charge table and the whole scan (all rows saved in
`ehs1_partial.json`), then stopped with a print error on the MUTATE row: that row's fitted amplitude A is <= 0, so
logA is undefined (None) and the print format failed. No MUTATE number, no word line was printed or read.

Fix, bookkeeping only (no row, layout, grid or word map changes):
- rows with A <= 0 print logA as "n/a" (nsig is still printed);
- MUTATE bites iff the mutant's G3M logA is at least 0.30 dex below the main row's, or, if the mutant's A <= 0 while
  the main row's A > 0, it counts as a bite (the model rose so far above the data that the amplitude is non-positive,
  which is more than 0.30 dex);
- the same "n/a" print in the WORD lines.
The script resumes from `ehs1_partial.json`; no scan row is recomputed. The rerun's log is `run_ehs1_rerun.txt`; the
first log is kept.
- `run_ehs1.txt`: the traceback's absolute paths are shortened to `<repo>/` (privacy); no other change.
