# Owner decision, 2026-12-04 (about 10:55 UTC): keep the DR4EA1 phase A fetch running

Written by the DR4CS1 / DR4EA1 side session on the owner's words in its own chat; committed alone, before the restart
watchdog it allows is started. kappa = 1/2 FITTED; footings never pooled; not theory closed. Nothing adopted.

## State when the word was given

The phase A fetch (`closure_2026_12_03/DR4EA1_epoch_screen/ea1a_fetch.py`, anonymous DataLink, at most 2 connections, 25 ids
per request) stopped at 10:09 / 10:34 UTC on the frozen refusal rule (one batch reset for about 70 minutes; criteria section 0
item 6, DEPARTURES D-EA1-04 item 2). The lead restarted it at 10:40 UTC with the same command and limits (D-EA1-L06); the
batch was delivered at 10:49 UTC. ESA's service keeps resetting requests on and off, so the same stop can recur many times
before phase A ends (projected about 18 December). Each stop left alone ends the driver and idles the fetch until a session
restarts it.

## The owner's words (verbatim)

**"keep it running and report when phase A finishes"**

## What is decided (the restart rule is this session's choice, stated for the owner's review)

1. A restart watchdog (`ea1a_keepalive.sh`) restarts the fetch and the driver after a stop caused by the service, with the
   same command and limits, from the manifest:
   - restartable stops only: "DataLink refused the connection" (early resets) and "batch ... failed N times" (server errors
     or timeouts);
   - it waits 30 minutes after the stop, then until the old driver has ended, then starts the fetch, waits for RUNNING, and
     starts a new driver;
   - each restart is a line in the data directory's `keepalive.log` and in the lane's status file; the departures note
     lists them when phase A ends.
2. It does not restart, and the lane stops and reports, on: a login request or redirect; HTTP 429 persisting through its
   back-off (ESA asking this machine to slow down); free disk below 150 GB; the transfer cap (the driver goes on); a
   STOP_REQUEST file; any stop it does not recognise; the same batch stopping the fetch twice in a row (splitting or
   skipping a batch needs the owner); more than 8 restarts in 24 hours.
3. Unchanged: route (anonymous DataLink only), at most 2 connections, 25 ids per request, every back-off and stop rule,
   the 60 GB cap, the samples, thresholds, pass marks and words. Phase B still starts only after phase A's DONE.
4. The session reports when phase A finishes (the driver's DONE line after S5, S6 and S7, or any driver stop), with the
   result first.
