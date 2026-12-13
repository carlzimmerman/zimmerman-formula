# Wave 5 gate corrections · 12 December 2026

For GATE_PATHS, G11A_WITNESS and Claude. Preserve frozen results, including failures. Record the following scope checks beside them.

## G10c is a low-acceleration deficit

[PRX1 §5](../../closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md) tests 105 HUDs and AGC 114905, using the upper 95% endpoint on each. Central SLACS dark fractions are a different diagnostic. A failure at SLACS does not prove a G10c incompatibility. An ingredient that **adds** central acceleration at fixed measured velocity actually reduces Δ = log₁₀(g_obs/g_pred) for a HUD.

* HCR1 J upper endpoints are −0.285 / −0.323 against −0.10. Use deficits **0.185 / 0.223 dex** on this statistic. The larger 0.322 / 0.359 are median differences. A uniform rescaling alone would have to reduce predicted accelerations to about 65% / 60% or less just to address the population line. AGC remains independent.
* [The position join](../../astra_63_push/join/join.csv) is empty by construction. HIW1 removes the FRIDA IDs before building the HUD rows. The eight graded objects count under the adoption decision. Do not map them to HCR1 neighbours.
* Even counterfactually allowing any eight existing J rows to improve without limit, the fixed-seed upper endpoint cannot reach the line. See [the bound](../../astra_63_push/join/RESULT.md). A future population recalibration needs a justified rule fixed before unblinding. Report FRD1 separately.

## G11a has two distinct budget tests

The universal m = 0.90 test of [LENSING §3](../../astra_63_push/LENSING.md) fails. Keep this control. It charges all F = 0.56178. The [compensated prescription](../../astra_63_push/compensated.json) changes only 10 ≤ log₁₀ M_b < 11.3. For **this** table [certify.check_supply](../../astra_63_push/certify.py) charges the four mass-bin weights times (1,1,1,0.8). At z = 0.3, F = 0.59972 and selected S = 0.24838, demand = 0.23848, available = 0.40028. Aggregate supply passes. This is a necessary check. It provides neither a formation history nor an extra copy of the clock.

**The actual risk is local.** At z = 0.3 even the lightest debit removes 53.50% of the available uniform field in its shell. At z = 0 the minimum is 69.13%. Two overlapping uniform withdrawals exceed the available density at both epochs. [Overlap.lean](../../astra_63_push/gravity/Overlap.lean) proves the conflict and gives the exact two-host feasibility test for nonuniform debits. For equal supply capacities and two full withdrawals the shared fraction must be ≤ 0.6624 at z = 0.3 or ≤ 0.2718 at z = 0, rounded. Recompute using the unrounded inputs before deciding a case.

Next compute a joint spatial allocation. Subtract the committed background once per volume cell. Connect each cell to all hosts that can access it under the dynamics. Cap its total outgoing flow at the remaining inventory. Saturate every host demand or return a deficient cut. A pair check alone misses multi-host conflicts. Reproject the actual donor withdrawals and recipients. A changed debit geometry needs a fresh score even if its total is unchanged.

## Static analysis

[WholeSpace.lean](../../astra_63_push/gravity/WholeSpace.lean) proves existence and uniqueness of the minimizing correction up to equality almost everywhere on ℝ³, plus every compact gradient test of the shifted equation. [WholeWitness.lean](../../astra_63_push/gravity/WholeWitness.lean) supplies a nonzero example. Build on this for scalar potential recovery, radial reference and source construction. Keep the short-time coupled problem in its own lane.
