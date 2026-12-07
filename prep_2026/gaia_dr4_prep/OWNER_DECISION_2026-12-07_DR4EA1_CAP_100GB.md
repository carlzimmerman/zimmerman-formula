# Owner decision, 2026-12-07 (about 01:28 UTC): the DR4EA1 lane's transfer cap rises from 90 GB to 100 GB

Written by the DR4CS1 / DR4EA1 side session; committed alone, before the code change. kappa = 1/2 FITTED; footings
never pooled; not theory closed. Nothing adopted.

## Context

- **The stop.** Phase A's resume on 2026-12-07 at 01:19 UTC stopped at once on the lane's shared transfer ledger:
  89.88 GB used, of which 88.88 GB came from the epoch-RV bulk route, against `ea1a_fetch.py`'s original 60 GB cap
  (D-EA1-L16, origin 806c2088d3).
- **The cap so far.** The owner's decision of 2026-12-06 had raised the lane's cap to 90 GB for the bulk route.
- **What phase A needs.** About 6 GB more through DataLink.
- **The question.** The session asked in its chat: "Raise the epoch lane's download cap from 90 to 100 GB so phase A
  can finish?" The coordinating chat put the same question to the owner, twice (about 01:23 and 01:24 UTC): "Raise
  the epoch lane's download cap from 90 GB to 100 GB so phase A can resume?"

## The owner's words (verbatim)

Typed in the coordinating chat (the main orchestrator session), read first-hand by this session in that session's
transcript as a user message:

**"raid the cap i dont give a fuck"**, followed by "we need fucking answers dammit that are crispy".

This session reads "raid" as "raise", and the decision as the 100 GB on the table, no more. A cap above 100 GB would
need a new number from the owner.

## What is decided

1. The lane's transfer cap (DataLink + bulk, one ledger) is 100 GB. `ea1a_fetch.py`'s constant changes from 60 GB to
   100 GB, recorded as D-EA1-L17.
2. Phase A resumes with the same command, limits, order, samples and rules. "No, full run only" (2026-12-05b) stands:
   if phase A's fetch reached this cap before its planned stars were in, its driver must not go on to S5. The session
   checks the headroom before the restart (about 10 GB, against about 6 GB needed).
