# WBC6 addendum 3 — decoy control for WBC8's clean candidate wb8_09-46: FROZEN CRITERIA

Frozen 2026-12-17, before the run. Committed with the script change only, no result.

Target: Gaia DR4 6736271134195442304 (WBC8 `wb8_09-46`, pair_id 46 in chunk wb8_09; hosts
6736294395734484480 / 6736294400055660800), G 17.15, 5,062 AU, Newtonian v_rel/v_esc 0.355,
y_fw 10.7 (a0-line boost 1.02), Dec −33.9 (outside Pan-STARRS), from
closure_2026_12_17/WBC8_framework_transition2_companions.

Method: WBC6 `FROZEN_CRITERIA.md` section 1, unchanged, on chunk wb8_09 only (1,000 cones):
`WBC6_decoys.py --chunks wb8_09` (8 decoys: 10 and 20 km/s in ±RA, ±Dec; same screen, DR4 flags,
R and Q). Reported: the target's own-cone decoy matches, and reliable+bound and claim-grade (Q)
decoy matches per cone, scaled to WBC8's 10,000 cones.

Outcome rule: passes if the target is recovered as R, Q and bound (Newtonian, central value) in the
real run and its own cone has 0 reliable+bound decoy matches. No imaging check is possible in PS1;
SIMBAD is not part of this addendum (unavailable on 2026-12-17).

Information only; adopts nothing; changes no gate word.
