# Owner decision, 2026-12-05 (about 15:13 UTC): at the DR4EA1 watchdog's 8-restarts-a-day cap, wait it out instead of stopping

Written by the DR4CS1 / DR4EA1 side session on the owner's words in its own chat; committed alone, before any code for it
is written. kappa = 1/2 FITTED; footings never pooled; not theory closed. Nothing adopted.

## State when the word was given

On 2026-12-05 ESA's DataLink service refused most requests of the phase A fetch. The fetch delivered 25 stars in the
6 hours before 15:06 UTC, 200 in 12 hours and 900 in 24 hours, against about 88 stars an hour over the 48 hours before.
In all, 5,220 of 39,961 planned stars were in. The fetch stopped on the refusal rule at 15:00 UTC (A1 batch 209), and the
watchdog's seventh restart in 24 hours was due at about 15:32 UTC. Earlier that day, in his decision of 2026-12-05 ("Yes,
keep restarting"), the owner kept the watchdog's cap of 8 restarts in 24 hours. At that cap the watchdog gives up and the
fetch waits for the owner's word. If the service kept refusing, the ninth restart within 24 hours would have been refused
at about 21:00 UTC.

Just before, the orchestrator session had relayed to this chat the owner's words "keep fetching the epoch bro" (said in
the coordinating chat at about 15:02 UTC), as a relay of his words only, not as an approval of anything new.

The session asked: "When the 8-restarts-a-day cap is hit, should the watchdog wait it out and restart instead of
stopping?", with the options "Yes, wait it out" and "No, stop for me". It described the change: when the limit is reached,
the watchdog waits until the oldest restart is more than 24 hours old, then restarts; it still never restarts more than
8 times a day, and it no longer stops to wait for the owner.

## The owner's words (verbatim)

**"Yes, wait it out"**

## What is decided

1. When a restartable stop finds 8 or more restarts in the last 24 hours, the watchdog does not give up. It waits until
   enough of the oldest restarts are more than 24 hours old for the count to fall below 8, then handles the stop as usual
   (the 30-minute cool-down, then the restart). The cap of 8 restarts in any 24 hours stays.
2. During that wait the watchdog still ends on `KEEPALIVE_STOP`, still gives up on `STOP_REQUEST`, and does not restart if
   `FETCH_STATE` changes.
3. Unchanged: the 30-minute cool-down, the restartable stops, the same-batch rule of 2026-12-05, and every stop that waits
   for the owner (login request, persistent 429, free disk below 150 GB, STOP_REQUEST, an unknown stop, RUNNING with no
   fetch, an old driver still alive). Route, 2 connections, 25 ids per request, the back-off, samples, fetch order,
   thresholds, S5-S7, EA1D1 and words unchanged.
4. Splitting or skipping a batch still needs the owner. The change is tested on stand-ins before the swap and recorded as
   DEPARTURES D-EA1-L12.
