# WBC6 addendum 2 — decoy control for WBC8's clean candidate wb8_07-900: FROZEN CRITERIA

Frozen 2026-12-17, before the run. Committed with the script change only, no result.

Target: Gaia DR4 5083637095296287488 (WBC8 `wb8_07-900`, pair_id 900 in chunk wb8_07; hosts
5083637335812644736 / 5083637335813040384), G 15.3, 15,520 AU, Newtonian v_rel/v_esc 0.64,
y_fw 0.997 (a0-line boost 1.19), from closure_2026_12_17/WBC8_framework_transition2_companions.

Method: WBC6 `FROZEN_CRITERIA.md` section 1, unchanged, on chunk wb8_07 only (1,000 cones):
`WBC6_decoys.py --chunks wb8_07` (8 decoys: 10 and 20 km/s in ±RA, ±Dec; same screen, DR4 flags,
R and Q). Reported: the target's own-cone decoy matches, and reliable+bound and claim-grade (Q)
decoy matches per cone in the chunk, scaled to WBC8's 10,000 cones.

Outcome rule: passes if the target is recovered as R, Q and bound (Newtonian, central value) in the
real run and its own cone has 0 reliable+bound decoy matches. This check says nothing about the
a0-line boost: boundness here is the Newtonian test. Epoch/imaging and SIMBAD are not part of this
addendum (SIMBAD unavailable on 2026-12-17).

Information only; adopts nothing; changes no gate word.
