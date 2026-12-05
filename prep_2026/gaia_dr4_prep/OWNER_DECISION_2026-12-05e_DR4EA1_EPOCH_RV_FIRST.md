# Owner decision, 2026-12-05 (about 20:27 UTC): fetch the epoch radial velocities first, then resume DR4EA1 phase A

Written by the DR4CS1 / DR4EA1 side session on the owner's words in its own chat; committed alone, before any code for it
is written. kappa = 1/2 FITTED; footings never pooled; not theory closed. Nothing adopted.

## Context

- **The GO.** The owner said "Yes, GO" in another chat to the epoch-RV and epoch-astrometry fetch for the members of the
  registered Gaia DR4 wide-binary sample (`closure_2026_12_05/OWNER_DECISION_2026-12-05d_EPOCH_RV_ASTROMETRY_FETCH_GO.md`,
  origin ab41d47cde; correction c65bbedea6). The epoch-astrometry half is this lane's phase A, already running. The
  coordinating chat handed the epoch-RV queue to this lane to size and sequence.
- **The product** (ESA DR4 documentation pages):
  - DataLink only, retrieval types `EPOCH_PARAMETERS_RVS_SINGLE` and `EPOCH_PARAMETERS_RVS_DOUBLE`, one record per
    transit.
  - Computed only for `external_apparent_grvs` <= 14.
  - Anonymous DataLink requests are capped at 50 sources each.
- **The sizing** (origin ed8faaba42, `closure_2026_12_03/DR4EA1_epoch_screen/ea1rv_size.*`):
  - 10,535 of the 14,832 sample stars have G_RVS <= 14; 3,772 of the 7,416 pairs have both members.
  - 211 anonymous requests per product, 422 for both.
  - About 6 days at the last 48 hours' pace of phase A, about 2 weeks at the last 24 hours'.
- **The question.** The session asked "When should the epoch-RV fetch run?", with the options "RV first" and "After
  phase A". It had said that RV first moves phase A's end by the RV fetch's duration, that "between" gives nothing over
  "before", and that the RV fetch uses well under 1 GB of disk.

## The owner's words (verbatim)

**"RV first"**

## What is decided

1. **Pause.** Phase A is paused cleanly: the watchdog is ended by its `KEEPALIVE_STOP` file, the fetch by its
   `STOP_REQUEST` file between requests, and the phase A driver ends on that stop. Nothing fetched so far is touched; the
   phase A manifest, samples, order and every registered rule are unchanged.
2. **The RV fetch.**
   - Stars: the 10,535 sample stars with `external_apparent_grvs` <= 14, in source_id order. The 100 stars with no value
     and the 4,197 above 14 have no epoch RVs and are not requested.
   - Products: both `EPOCH_PARAMETERS_RVS_SINGLE` and `EPOCH_PARAMETERS_RVS_DOUBLE` for every one of them, in requests of
     at most 50 source_ids (ESA's anonymous cap).
   - Route and limits: anonymous DataLink only (the owner's login is not used), at most 2 connections, and nothing else
     of this lane on DataLink while it runs.
   - The same rules as phase A: the refusal back-off, a login request or persistent HTTP 429 stops it for the owner, free
     disk below 150 GB stops it, a `STOP_REQUEST` file stops it, and it is resumable from its own manifest.
   - After a refusal stop it waits 30 minutes and resumes, at most 8 times in any 24 hours; at that cap it waits for the
     window (the owner's decisions of 2026-12-05 and 2026-12-05c, applied to this fetch).
3. **Reading.** The raw RV files land unread. No epoch-RV value is opened, scored or summarised until the coordinating
   chat's pre-registered RV-stability veto allows it (DR4RVV1, origin 77cfaa3f9e: converter committed first, then
   `--calibrate`, `--counts`, `--score` once). The fetch reads only the source_id column of each file, to record which
   stars returned records.
4. **Resume.** When the RV fetch ends, phase A resumes with the same command, limits and watchdog as before, from its
   manifest.
5. **Scope.** The controls' and field stars' epoch RVs are NOT part of this decision; they need the owner's own word.
