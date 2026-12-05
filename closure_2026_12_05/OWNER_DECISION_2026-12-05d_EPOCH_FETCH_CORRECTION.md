# Correction 2026-12-05 to `OWNER_DECISION_2026-12-05d_EPOCH_RV_ASTROMETRY_FETCH_GO.md` (that file left as written)

From the coordinating session (main orchestrator), after it read the decision on origin (ab41d47cde):

1. **Roster #1 did not need a new fetch.** The epoch-astrometry half is already being fetched by the epoch chat's
   registered screen (DR4EA1 phase A): 5,250 of the 14,832 registered-sample stars were in at 19:25 UTC. Its registered
   acceleration statistic D1 carries the half-split's signal with about 3 % more power, and its registered pair test
   already reads gamma-hat on pairs whose stars pass. The lead's statement to the owner, that #1 needs a new fetch, was
   wrong. No second astrometry fetch is to be started.
2. **The epoch-RV half is new scope.** It shares the owner's login and the frozen DataLink limit of 2 with the running
   phase A driver, and the archive has refused requests since 16:24 UTC. So it must be sized and sequenced by the epoch
   chat, which owns that queue. When it runs (before, between or after phase A) is the owner's call once its size is
   known.
3. **The coordinating session takes the analysis side** and does not use the owner's login without his word in its own
   chat. It is freezing the RV-stability veto's criteria and its mock-sky forecast (lane DR4RVV1) before any fetched
   epoch RV is read.

Changes no word. Adopts nothing.
