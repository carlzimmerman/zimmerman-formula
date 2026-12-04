# Owner decision, 2026-12-04 (about 20:45 UTC): split DR4EA1 phase A batch A1 176

Written by the DR4CS1 / DR4EA1 side session on the owner's words in its own chat; committed alone, before any code for it
is written. kappa = 1/2 FITTED; footings never pooled; not theory closed. Nothing adopted.

## State when the word was given

The phase A fetch (`closure_2026_12_03/DR4EA1_epoch_screen/ea1a_fetch.py`, anonymous DataLink, at most 2 connections, 25 ids
per request) stopped twice in a row on batch A1 176 (25 catalogue stars): ESA's service reset that request 14 times from
15:44 to 18:19 UTC and never delivered it, while batches 170 and 177-179 were delivered in the same hours; 12 of the 14
resets came with no other request of ours in flight. The restart watchdog (decision 2026-12-04, "keep it running") gave up
at 18:43 UTC on its rule "the same batch stopping the fetch twice in a row (splitting or skipping a batch needs the owner)"
(DEPARTURES D-EA1-L09). Delivered then: K0 20 and A1 4,475 of 14,832 catalogue stars.

The session offered three routes: split the batch (recommended), skip its 25 stars, or restart unchanged later.

## The owner's words (verbatim)

**"Split batch 176"**

## What is decided (the split's details are this session's choice, as offered, stated for the owner's review)

1. Batch A1 176 only (phase A; no other batch, no phase B queue) is requested in groups of 5 of its ids, in source_id
   order. A group still refused after the full refusal back-off (60 ... 1,200 s, about 70 minutes) is requested one star at
   a time. A star refused on its own after the full back-off is recorded in the manifest as without epoch data
   (`missing`, marked `refused_alone`); it is not re-requested later (no queue R retry for it).
2. Guard: a group or star counts as refused on its own only if another request of ours was delivered during its back-off
   (the service was answering). If nothing was delivered meanwhile, the fetch STOPS with the usual refusal stop, and the
   watchdog's rules apply unchanged (one restart, then it gives up on the same batch).
3. Unchanged: route (anonymous DataLink only), at most 2 connections, at most 25 ids per request, every back-off and stop
   rule (429, login request, failures, disk, cap, STOP_REQUEST), the samples, thresholds, pass marks and words. Phase B
   still starts only after phase A's DONE.
4. The change is tested on stand-ins before the restart, recorded as departure D-EA1-L10, and the fetch, driver and
   watchdog are restarted with the same command and limits. The phase A report lists every star of batch 176 recorded as
   without epoch data.
