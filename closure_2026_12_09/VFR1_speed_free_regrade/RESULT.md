# VFR1 RESULT: SR_LAW's 13 recovered expressions do not survive without the measured rotation speed

Written 2026-12-09.
- Criteria: `FROZEN_CRITERIA.md`, committed alone first (0ccb484e06).
- Departure D1: `DEPARTURES.md` (e79128cc25), made before any number with the speed removed.
- Ran once: `vfr1_main.out` / `.json`, and the mutant `vfr1_MUTATE.out` / `.json`.

Information only. Adopts nothing, changes no gate word: **G10c stays FAILS / FAILS.** kappa = 1/2 and 5.41
FITTED. Footings never pooled. No network.

## Verdict (3 lines)

1. **Word, canonical: NO SURVIVOR WITHOUT MEASURED SPEED.**
   - 13 of 13 expressions survive with the measured speed (S0).
   - 0 survive in either grading mode when the speed is replaced by the law's speed from baryons (S1).
   - 0 survive with Newton's speed (S2).
   - Alt: NOTHING TO REGRADE.
2. **Why: the 13 rebuild the residual from its own definition.**
   - The residual D is built from the measured speed: `D_kin = 2 lv - lr - lgb - log10 nu + c`. This identity
     correlates with D at r = 0.973 for the HUDs (exact to 1e-4 on the loader's own chain) and r = 0.977 for SPARC.
   - With the measured speed, each expression's F tracks D at r = +0.96 to +0.98 on the HUDs.
   - With the law's speed, that falls to r = -0.29 to +0.09, and the HUD median after correction goes back to
     -0.62 to -0.65, the uncorrected -0.647.
3. **The audit was right on both counts:**
   - SR_LAW's G10a shortcut threw these 13 out wrongly;
   - they are not predictions.

   No speed-free symbolic search has ever been run (SR_LAW erratum E4); FROZEN_CRITERIA section 5 names it.

## Controls (all PASS before any word was read)

| control | what it checks | result |
|---|---|---|
| K0 | under S0, reproduce SR_LAW's front values and the audit's joint set | front values reproduced for all 111 expressions to 1.1e-16; joint set is the audit's 13 in both modes, 0 on alt. None of the 13 fails A6 once erratum E2 is fixed. |
| K1 | the 24 expressions that use neither x2 nor x7 are unchanged by S1 and S2 | max \|dF\| = 0 |
| K2 | the planted identity itself, `F = 2 lv - lr - lgb - log10 nu + c` | passes A7 with the measured speed (HUD median +0.052). Under S1 it is 0 on every HUD to 4e-16 and fails A7 (-0.647 / -0.686). The substitution removes the speed. |
| K3 | substitution sanity | HUD law speed matches the loader's chain to 1.2e-4; SPARC `V_law^2/R` matches the law field to 4e-16. Both footings. |
| MUTATE | law speed built with a0 x 10 | K3 fails (0.76 / 2.1) -> NO VERDICT, as required: the control bites |

## The 13, one by one (canonical; grading mode global S / local multiplier)

| run | with the measured speed (S0) | with the law's speed (S1) | S1: test AUC, separation, HUD median after | with Newton's speed (S2) |
|---|---|---|---|---|
| r3 | SURVIVES / SURVIVES | FALLS: A1, A2, A7 | 0.64, +0.02, -0.634 | FALLS: A1, A2, A3, A3b, A4 |
| r4 (x3) | SURVIVES / SURVIVES | FALLS: A1, A2, A7 | 0.56-0.65, -0.01 to +0.02, -0.617 to -0.634 | FALLS: A2, A3, A3b, A4 |
| r5 (x8) | SURVIVES / SURVIVES | FALLS: A1, A2, A7 | 0.19-0.66, -0.05 to -0.01, -0.634 to -0.647 | FALLS: A2 (+A1 on 4), A3, A3b, A4 |
| r6 | SURVIVES / SURVIVES | FALLS: A1, A2, A7 | 0.72, +0.02, -0.647 | FALLS: A2, A3, A3b, A4 |

Each expression is printed in full, with its correlations, in `vfr1_main.out`.

**What the two substitutions do:**
- **Law's speed (S1):** the expressions stop separating the HUDs from SPARC (AUC well under the 0.80 line;
  separation about 0 against 0.50). They leave SPARC alone: G10a rms 0.056-0.059, median mass-to-light 0.58-0.61,
  inside the line. So under S1 they are close to no correction at all.
- **Newton's speed (S2):** the Newtonian baryonic speed is far below the measured one, so F turns strongly negative
  everywhere. The HUD median overshoots to +0.08 / +0.17, and SPARC is wrecked (G10a rms 0.215-0.238 against
  0.066).

Neither substitution leaves a formula that both separates the HUDs and keeps SPARC.

## What this changes on the record

- SR_LAW's old word (NO-GO, from the shortcut) is withdrawn (SR_LAW erratum). Its replacement: **with the measured
  speed, 13 canonical expressions pass every criterion; without it, none does.** The 13 are the kinematic identity,
  not a law.
- **By-hand guess** (FROZEN_CRITERIA section 4: all 13 fall under S1, chiefly on A7 and A1 / A2; r(F, D) on HUDs
  >= 0.9 under S0): **right** on all three counts.
- **Still open, not run here:** a speed-free search on {lmb, lr, lsig, fg} with like-for-like lgb, A6 fixed, and
  the faithful PD1 grade. That is a separate lane, opened only on Carl's word.
