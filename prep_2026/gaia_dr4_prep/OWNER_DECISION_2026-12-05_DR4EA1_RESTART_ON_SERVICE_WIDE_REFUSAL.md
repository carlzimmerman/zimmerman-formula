# Owner decision, 2026-12-05 (about 02:05 UTC): the DR4EA1 watchdog keeps restarting through a service-wide refusal

Written by the DR4CS1 / DR4EA1 side session on the owner's words in its own chat; committed alone, before any code for it
is written. kappa = 1/2 FITTED; footings never pooled; not theory closed. Nothing adopted.

## State when the word was given

On the night of 2026-12-04 to 12-05, ESA's DataLink service refused nearly every request of the phase A fetch: the fetch
stopped on the refusal rule at 22:11 UTC (batch A1 176's fifth group, while batch 181 was refused too) and at 00:45 UTC
(batch 194, while batches 186 and 195 were refused too); the watchdog restarted it at 22:45 and 01:15 UTC. Under the
decision of 2026-12-04 ("keep it running", item 2) the watchdog gives up when the same batch stops the fetch twice in a
row, a rule meant to catch a batch that is itself the problem (as A1 176 looked at first). During an outage of the whole
service it would stop the fetch overnight for the owner's word instead.

The session asked: "Should the watchdog keep restarting when ESA refuses everything, even on the same batch?", and
described the change: before giving up on a repeat, the watchdog checks whether anything was delivered in the 70 minutes
before the stop; if nothing was (the whole service was refusing), it restarts as usual; if other batches were delivered
(the batch looks like the problem), it still gives up and waits for the owner; the 8-restarts-a-day cap, the 30-minute
cool-down and every other stop stay as they are.

## The owner's words (verbatim)

**"Yes, keep restarting"**

## What is decided

1. The watchdog's same-batch rule applies only when something was delivered in the 4,200 s (the refusal back-off) before
   the stop. "Delivered" is read from the manifest's last write (`manifest.jsonl` changes only when a batch lands); the
   stop time from `FETCH_STATE`'s last write.
2. Unchanged: at most 8 restarts in 24 hours (the count is now rebuilt from `keepalive.log`, so a new watchdog keeps the
   earlier restarts), the 30-minute cool-down, the restartable stops, and every stop that waits for the owner (login
   request, persistent 429, low disk, STOP_REQUEST, an unknown stop, RUNNING with no fetch). Route, 2 connections, 25 ids
   per request, back-off, samples, thresholds and words unchanged.
3. Splitting or skipping a batch still needs the owner. The change is tested on stand-ins before the swap and recorded as
   DEPARTURES D-EA1-L11.
