# Owner decision, 2026-12-06 (about 22:54 UTC): the remaining epoch-RV stars from ESA's bulk files, rigorously

Written by the DR4CS1 / DR4EA1 side session; committed alone, before any code for it is written. kappa = 1/2 FITTED;
footings never pooled; not theory closed. Nothing adopted.

## Context

- **What was fetched.** The epoch-RV fetch (owner decision 2026-12-05e "RV first", origin 0d0187a313; D-EA1-L13) fetched
  89 of 211 batches through DataLink: 4,450 of the 10,535 sample stars with G_RVS <= 14, all with records.
- **The outage.** ESA's DataLink data server has answered HTTP 503 since 17:44 UTC on 12-06 ("temporarily unable to
  service your request due to maintenance downtime or capacity problems"). The retries at 18:09, 18:58 and 22:53 UTC
  all met 503. The machine was rebooted at about 20:08 UTC.
- **The other source.** ESA's bulk repository (cdn.gea.esac.esa.int/Gaia/gdr4/Spectroscopy/) is up and holds the same
  products as Parquet files (`RvsEpochParametersSingle`, `RvsEpochParametersDouble`). One file's footer schema shows the
  same 32 columns, in the same order, as the DataLink SINGLE files; only metadata was read.
- **The size.** By the repository's size listings, the 6,085 stars not yet fetched sit in 304 SINGLE files (74.9 GB)
  and 303 DOUBLE files (under 0.1 GB). The lane's transfer ledger stood at 10.79 GB of its 60 GB cap.
- **The question.** The session asked, in its chat: "Fetch the remaining 6,085 RV stars from ESA's bulk files (75 GB
  download) instead of waiting?" It explained that a yes means 304 files streamed one at a time, the cap rising from
  60 GB to about 90 GB, about 2 hours to build and test and about 1 hour to download, and that the 4,450 stars already
  fetched stay as they are.

## The owner's words (verbatim)

The owner answered in the coordinating chat (the main orchestrator session), not in this one. His earlier words there
that evening: "try the download again too" (about 20:53 UTC), "try rv download" (about 21:08), "any other mirror or
anywhere that has it?" (about 21:12). At about 22:54 UTC, right after that session told him "the faster bulk-file route
still needs your answer in the epoch chat", he typed:

**"we need RV rigorously bro quit holding me back"**

This session read that line first-hand in the coordinating session's transcript, as a user message, before writing
this file. It reads the line as his yes to the bulk route and to the higher cap that route needs, with nothing on the
science side loosened.

## What is decided

1. **Route.** The 6,085 sample stars not yet fetched (DataLink batches 89-210) are taken from ESA's bulk repository:
   - every SINGLE and DOUBLE file whose region holds one of them;
   - each file verified against the repository's `_MD5SUM.txt`, read for those stars' rows, then deleted (streamed);
   - at most 4 connections (inside the frozen 8-connection bulk limit), anonymous, a generic client name.
2. **Cap.** The lane's transfer cap (DataLink + bulk) rises from 60 GB to 90 GB. The 150 GB disk floor and the
   `STOP_REQUEST` stop are unchanged.
3. **Rigour first.** Before any star's rows are taken from a bulk file:
   - the extractor passes stand-in tests on synthetic Parquet files;
   - a row-selection check compares, for stars already fetched through DataLink, their source_id + transit_id lists in
     the bulk files with those in the DataLink files (no other column, no value). Any difference stops the route and
     goes back to the owner.
4. **One source per batch.** DataLink is stopped while the bulk route runs, so no batch comes from both. The 4,450 stars
   already fetched stay as DataLink delivered them. The 8-a-day restart cap is a DataLink rule and does not apply here.
5. **Unchanged.** No epoch-RV value is read before the fetch reads DONE. Then, in order: the committed converter,
   `--calibrate` (calibration.json committed), `--counts` (to the coordinating chat), and `--score` once. The coordinating
   chat's source-switch departure for DR4RVV1 (D8) is committed before the first real bulk file is used, and the source
   switch is disclosed wherever the result is reported. Phase A resumes, unchanged, after the RV fetch.
