# A0ZB3: does "flat a0 is excluded by MUSE-DARK" survive when the baryons don't come from an LCDM halo fit?

**Question.** A0ZB1 read the flat-a0 law as EXCLUDED against MUSE-DARK III's a0(z) bins. Those bins' baryonic
accelerations come from a disc plus DC14 LCDM-halo fit with a fitted stellar mass. This lane re-grades the same branches
(flat, rho_DE(z), a0 ~ E(z), plus III's own law and A0ZB2's LCDM proxy) on baryons built without that fit. The baryons
are the SED stellar mass plus main-sequence H2 plus HI, set in the model's own geometry, so the fitted mass cancels. The
total acceleration is the model's own velocity at R_e, with the pressure term included. Each branch gets a slope word and
a level word on both footings (canonical 9.36e-11, alt 1.131e-10), never pooled. Criteria were frozen first
(`A0ZB3_CRITERIA.md`). Every known-answer control passed, and a planted-rise twin was caught.

**Answer, in three lines.**
1. **Slope.** Flat and rho_DE(z) are NOT EXCLUDED on both footings, in every row checked. This FLIPS A0ZB1's EXCLUDED.
   a0 ~ E(z) and III's law are EXCLUDED in the primary (FLIPS for E(z)), but not in the no-pressure or gas-bound rows.
   The LCDM proxy is NOT EXCLUDED (HOLDS against A0ZB2).
2. **Level.**
   - The data now sit BELOW every branch. CFG198's "level above the footings" was withdrawn by CFG199.
   - Flat-canonical reads EXCLUDED by 0.0006 dex and needs a0 x 0.70. Flat-alt reads EXCLUDED and needs a0 x 0.58.
   - rho_DE(z)-canonical is NOT EXCLUDED. E(z), III and the anchored proxy are further below.
   - A0ZB1's level exclusions HOLD in word but with the direction REVERSED.
3. **No level word is robust.** Gas, H2, kernel and pressure each move it.

So A0ZB1's "flat a0 EXCLUDED" rested on the fitted-mass route. On halo-free baryons the slope no longer excludes flat a0,
and the level is a face-value edge case. The record's standing grade, MUSE-DARK III NON-DIAGNOSTIC, stands beside this.
Nothing here says which stellar mass is right. Adopts nothing.

Details: `RESULT.md`. Lean: `A0ZB3.lean` exit 0, `A0ZB3_MUTATE.lean` exit 1.
