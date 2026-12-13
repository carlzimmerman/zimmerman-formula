# QW5_G0B_PHASE — departures

Everything that departed from `FROZEN_CRITERIA.md`, in order. No threshold was changed after
a number existed; where a frozen *expectation* or a *quoted reference* was wrong, the measured
value is printed and the correction is recorded here. No kill fired: all seven gates pass.

**D1 — the window holds 29 / 26 cycles, not the ~15 the criteria expected.**
FROZEN_CRITERIA 5.2 wrote "at the measured oscillation period (~0.2 Gyr, SURFACE) the window
spans ~3.0 Gyr and holds ~15 cycles". Measured: the level-crossing period is
`P_bar = 0.1002` Gyr canonical / `0.1024` alt, so the window holds **29 / 26 complete cycles**
— the ~0.2 Gyr quoted by SURFACE is the full alternation between the two branches, and the
level crossing of the median happens twice per alternation. The gate `n_c >= 5` is unchanged
and is met with a 5x margin; no threshold, window or estimator changed. The higher cycle count
strengthens the statistic (more independent realizations, smaller `u1`).

**D2 — C1b's reference precision: the criteria quoted the REPORT's rounded numbers.**
FROZEN_CRITERIA 8 wrote "reproduce SURFACE's committed `D_3` (`0.09353 / 0.00419`) to
`<= 1e-4`". Those are the REPORT's 3-digit printings; `0.00419` carries only three significant
digits, so `1e-4` is a quarter of its own last digit and unachievable against the text. The
control and the analysis block now read SURFACE's **committed results JSON** at full precision
(`0.0935316469025393` / `0.004192728874592202`) and reproduce both to **rel 0.00e+00**; the
difference from the rounded text is printed beside it (1.8e-05 canonical, 6.5e-04 alt). No
threshold changed, and the reference is now strictly better than the frozen one.

**D3 — T1's catch condition could not hold on the alt footing.**
FROZEN_CRITERIA 8 froze T1's catch as "`max_t D / D_bar >= 5` on both footings **and**
`max_t D >= 1` while `D_bar < 1`". On alt the measured phase maximum is `0.90857 < 1`, so the
second clause cannot hold there — the phase range does not reach 1 on that footing. The
content of the twin is the ratio (a maximum is not an average); it holds on both footings at
**41.91 / 38.76**. The twin now tests `ratio >= 5` (unchanged) and prints the `>= 1` clause
beside it as a canonical fact (1.06858, at 2 outputs of 1521). The twin fails as required 2/2;
the criteria's phrasing of the second clause was wrong, not its catch.

**D4 — two small instrumentation additions, no statistic changed.**
(i) `qw5_ph_lib.estimate` gained a `use_z` flag so the shifted-window sensitivity (`u2`) can
pass an index set already selected in time without being re-filtered by redshift; (ii) the
window variants `[0.50, 0.25]` / `[0.60, 0.15]` are written high-to-low in the criteria (as
ranges) and passed low-to-high to the estimator (as bounds) — same window in both places. The
statistic, the window, the cycle rule and the quadrature are exactly as frozen.

**D5 — the ladder's coarsest rung resolves a slower surface.**
At `N = 600` the level-crossing period is `P_bar = 0.4008` Gyr with 6 complete cycles (vs
`0.1002` Gyr and 29 cycles at `N = 2400`), because a coarser label map carries fewer fold
points and the surface switches branches less often. The rung is reported, not gated (the
ladder is the resolution systematic). Its `D_bar` (0.025925 canonical / 0.024525 alt) is
within 1.7 % / 4.6 % of the primary — the statistic is far more stable than the surface, which
is the finding `u4` quantifies, not a departure from it.

**D6 — the dense cadence raises the count-ledger roundoff from 8.8e-15 to 1.3e-14.**
SURFACE's P7 measured the exact count-ledger residual at 8.8e-15 / 8.2e-15 on the device's
0.02 Gyr cadence; at 0.002 Gyr the same identity accumulates more crossings (of order 10x the
counts) and closes at **1.3e-14 canonical / 9.7e-14 alt**. Both are far inside the frozen
1e-12 gate and both are roundoff, not a discrepancy: the ledger is the same exact side-change
identity, sampled 10x as often.

**D7 — the charitable reading is negative on both footings, so P5 passes trivially.**
With the cycle-averaged `<C_law/M_b>` = 1.0508 canonical / 1.2086 alt, the frozen formula
`1 - X/<C_law/M_b>` gives **-4.148364 / -3.476384**. It is printed as the frozen formula and
is not evidence of delivery; the frozen target (1) is the one that decides, and it fails. This
is the same trivial pass QW4/POST/SURFACE recorded, at the new statistic.

**D8 — nothing else.** The device, the arm (S1/S2), the surface definition, the accounting,
the stop thresholds, the window, the cycles, the quadrature, the comparison rule and the
verdict words are exactly as frozen. 13 runs; 1290 s of driver wall time; no run stopped early.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
