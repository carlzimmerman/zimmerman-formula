# SHO36 departures

1. **Added after the first run's numbers were seen** (`sho36_firstrun.out` is that run; its lines are unchanged in `sho36.out`). In that run the best kappa of L1 over
   all bins (0.580) lay below the best values of both halves (0.783 inside 12 kpc, 0.623 outside), which needed an explanation. Added, as information: the size of the
   overall-level shift each fit uses, and the fit with that term dropped; the in-plane rows of the DR4 score per version; an estimate for gate row G12 on the halo-free
   corners; the chi2 difference set against its own expected spread; the distance of the wanted stellar mass from the heaviest halo-free corner.
   No planned number, rule or word was changed.
2. Lane data path: KAP1's text names the curve relative to the release-day folder; the full path is in PLAN.md section 3.
3. PLAN.md says other results are not rerun. The G12 estimate uses this lane's own chi2 rise with the record's stored delta; the scorer LFL1 was not run.
