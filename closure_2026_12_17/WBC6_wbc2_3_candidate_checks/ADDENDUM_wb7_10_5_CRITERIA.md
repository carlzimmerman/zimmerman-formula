# WBC6 addendum — decoy control for WBC7's clean candidate wb7_10-5: FROZEN CRITERIA

Frozen 2026-12-17, before the run. Committed with the script change only, no result.

Target: Gaia DR4 6233808717027514624 (WBC7 `wb7_10-5`, pair_id 5 in chunk wb7_10; hosts
6233808785747677824 / 6233808824407848832), the one clean uncatalogued candidate of
closure_2026_12_17/WBC7_framework_transition_companions.

Method: WBC6 `FROZEN_CRITERIA.md` section 1, unchanged, on chunk wb7_10 only (1,000 cones):
`WBC6_decoys.py --chunks wb7_10` (8 decoys: 10 and 20 km/s in ±RA, ±Dec; same screen, DR4 flags,
R and Q). Reported: the target's own-cone decoy matches, and reliable+bound and claim-grade (Q)
decoy matches per cone in the chunk, scaled to WBC7's 10,000 cones.

Outcome rule for this check: passes if the target is recovered as R, Q and bound in the real run
and its own cone has 0 reliable+bound decoy matches. Recorded alongside (from the same day, not
re-run here): PS1 DR2 position at 2011.83 lies 12 mas from the DR4-motion prediction vs 158 mas for
zero motion; SIMBAD lists it as 2MASS J15524513-2705560 (single star, no companion designation),
which under WBC5's rule counts as a SIMBAD match.

Run only after the WBC9 chunks running on this machine finish. Information only; adopts nothing;
changes no gate word.
