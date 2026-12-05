# Owner decision 2026-12-05: GO for the epoch-RV and epoch-astrometry fetch on the DR4 wide-binary sample

The owner's words, 2026-12-05, in answer to "Do you give the GO for the epoch-RV and epoch-astrometry fetch on the
wide-binary sample?": "Yes, GO".

## What was put to him

He had pasted a roster of eight tests. The lead mapped them against the record:
- six are done or are not tests of form B;
- #1 (an epoch split of the 66-month baseline) and #3 (a multi-epoch RV veto) are open, and both need a new fetch.

The proposal was:
- **What is fetched:** epoch radial velocities and epoch astrometry for the members of the registered Gaia DR4
  wide-binary sample.
- **How:** through the owner's Gaia login (the DP9 hook only, no credential in any file or log), throttled, and sized
  before it starts.
- **Who runs it:** the lane goes to the coordinating session, which runs the gamma lanes (DR4TS1, DR4TS2, DR4TS3,
  DR4TIA1), rather than a parallel copy.

## Scope of the GO

- It covers only those two products for the members of the registered wide-binary sample (DR4TS1's open T3, and the
  epoch split DR4TS2 named as a need).
- Any other fetch needs its own word.
- The registered DR4 label stays UNDECIDED on both footings. Results are POST HOC information unless a new frozen
  criterion is committed first, before any fetched value is read.

## Unchecked before use (from the pasted roster)

None of these are in the record's DR4 inventory; each must be checked against the ESA archive documentation before a
script relies on it:
- the archive limits it quoted (5 concurrent jobs, a 50-job queue, a 5,000-source DataLink cap);
- the "4.1 %" hierarchical-triple share;
- the table names `rvs_epoch_parameters_single` / `_double`.

DR4's known-issues page says `has_epoch_rv` is wrongly true for about 296 M sources, and that only about 40 M have
epoch RVs (filter on `external_apparent_grvs < 14`).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
