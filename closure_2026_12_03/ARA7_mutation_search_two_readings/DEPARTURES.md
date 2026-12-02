# ARA7 — departures from FROZEN_CRITERIA.md (7bf1fc2897)

> The registered Gaia DR4 wide-binary label is UNDECIDED on both footings. kappa = 1/2 FITTED; adopts nothing.

## D1 (2026-12-02 about 23:55 UTC): post hoc reading (a) is replaced by (a'); gates unchanged

- **Why.** The lead's lane DR4BT1 (`closure_2026_12_03/DR4BT1_boost_or_contamination/RESULT.md`, pushed; post hoc,
  frozen word withheld) changes what a real boost could be.
  - In the cleanest RUWE third (2,472 pairs) the binned excess over Newton + noise is +0.010 +- 0.015. That is 6.0 / 7.6
    sigma below the bare law's prediction for the same pairs.
  - The lowest-acceleration third of those pairs reads +0.044 +- 0.022, against the bare law's +0.152.
  - The excess rises with RUWE at fixed acceleration (4.56 sigma) more than with low acceleration at fixed RUWE
    (2.87 sigma, and a companion template also produces that slope).
- **The change.** The full pooled value (reading (a)) is no longer a target. Reading (a') takes its place: a draw's
  predicted binned excess for DR4BT1's cleanest RUWE third, using DR4BT1's machinery read-only. The draw is REPORTED
  under (a') if it lies within 2 sigma of both +0.010 +- 0.015 (overall) and +0.044 +- 0.022 (lowest-acceleration
  third).
- **What stays.** Reading (b) and every gate are unchanged. Readings are POST HOC lines, never gates.

## D2 (2026-12-03 about 00:10 UTC): reading (a') sharpened to two statistics together; gates unchanged

- **Why.** Two more of the lead's lanes, both pushed and post hoc.
  - VET1 (`closure_2026_12_01/VET1_dr4_information_vetoes/RESULT.md`): the frozen gamma-hat does not move under the
    information vetoes (1.1500 +- 0.0500 / 1.1575 +- 0.0500 after both). The survivors' binned excess is
    +0.0353 +- 0.0097, against the removed pairs' +0.206 +- 0.034.
  - DR4PMA1 (`closure_2026_12_03/DR4PMA1_motion_change_companion_test/RESULT.md`): the binned level follows the DR3-to-DR4
    motion change, while gamma in pairs with both stars quiet stays 1.1775 +- 0.078 / 1.1275 +- 0.076.
- **The change.** A draw is REPORTED under (a') if, from the same force law and with ARA5's code, it gives both:
  - gamma_v through the frozen estimator in 1.10-1.15, within 1 sigma of 1.1375 +- 0.0475 / 1.1575 +- 0.0487;
  - a pooled binned excess of +0.01 to +0.04 over 2-30 kAU (VET1 survivors +0.035; cleanest RUWE third +0.010).
- **What stays.** D1's cleanest-third line is printed beside. Reading (b) and every gate are unchanged.
