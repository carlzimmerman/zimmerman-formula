# LCC2 result: the slow action follows from the relativistic one, proved in Lean

2026-12-24. **Word: PROVED.** U1 to U8 hold exactly as [frozen](LCC2_Statement.lean) in 0abfc49b37, before any proof. **Information only: adopts nothing, moves no gate word.** kappa = 1/2 and 5.41 are FITTED; the statements hold for every G > 0 and a0 > 0, so for both footings alike, never pooled. No data were read.

With [LCC1](../LCC1_calm_charge_in_lean/RESULT.md) the chain in Lean now runs, for matter at rest: **relativistic action -> slow action -> law of galaxies**, for a body of any shape, with no form of the metric assumed.

## What is proved

| | in words | file |
|---|---|---|
| U1 | sqrt(-g) R, with the curvature built from its definition, is Einstein's form with first slopes only plus a divergence, for every metric | [Curvature](LCC2_Curvature.lean) |
| U2 | theta is the divergence of the clock's direction | same |
| U3 | with momentum and factor varied away, a stream's part is -M sqrt(-g(V,V)), and it can only move slower than light | [Stream](LCC2_Stream.lean) |
| **U4** | **the slow limit:** for any two sets of fields at rest that agree outside a ball, the change of the relativistic action times c^4 tends to the change of the slow action. All ten parts of the metric are free | [Near](LCC2_Near.lean), [Limit](LCC2_Limit.lean) |
| U5 | whatever the rest of the metric is, where the slow action is stationary, LCC1's action is, with Phi = -h_00/2 | [Weak](LCC2_Weak.lean) |
| U6 | and back: LCC1's fields solve the slow equations of the whole metric, with one potential for matter and light | same |
| **U7** | **so the law of galaxies follows from the slow limit of the relativistic action,** eps included | same |
| U8 | a moving bit: the same limit, and its path is X'' = -grad Phi - f grad y | [Run](LCC2_Run.lean) |

**Five altered statements are proved false** ([False](LCC2_False.lean)): U1 without the divergence; space left flat while the clock's rate is bent; a stream at any speed; free charge that feels the push; Lambda left out.

**Two more, written after U1 to U8 were done and so not frozen** ([Extra](LCC2_Extra.lean)): for smooth metrics at rest the divergence of U1 drops out of every change inside a ball; and RFM3's term kap mu, which the frozen action leaves out, does not reach the slow limit.

## Checks

- [build.sh](build.sh) compiled LCC1 and LCC2 from source in an empty folder: **ACCEPTED, 23 files, no `sorry`** ([build.out](build.out)).
- 17 of 17 printed theorems rest on Lean's three standard axioms alone.
- 6 of 6 wrong proofs refused, and a planted hole was seen ([MUTATE](LCC2_MUTATE.lean)).
- The definitions gave the known answers for de Sitter, Schwarzschild and a round 3-sphere, 7 of 7 ([out](lcc2_known.out)); with the sign of gravity's action turned, 4 of 7 fail.

## What this does not say

- **Not that the theory is right.** Nothing here touches kappa, 5.41, the threshold, eps, K, q or 900 km/s, or the Milky Way, where the calm-charge form fails.
- **It is a limit of the action, not of its solutions.** That exact relativistic solutions lie near the slow ones is not proved.
- **Fields at rest.** One bit may move (U8). Waves, the expanding universe and fields that change in time are still RFM3's computer algebra. *(Added later on 2026-12-24: [LCC3](../LCC3_expanding_universe/RESULT.md) now proves the expanding universe in Lean, for uniform space. The rest of this line stands.)*
- **nu and kap are given numbers.** U7 is for an isolated body, with nu = 0 and Lambda = 0. How the means over a slice fix them is not treated.
- **Lean checks the proofs, not the reading.** `rel` in the statement was written by hand from RFM3's action, for fields at rest in the clock's own time. Whoever doubts it should compare those lines.
- **What is old:** U1 is Einstein's own form of his action, and Newton's gravity as the slow limit is textbook. What is ours is only that the push, the clock and the calm charge go through with it.

Changes against the criteria: [DEPARTURES.md](DEPARTURES.md).

**Added 2026-12-24:** what is proved here is about galaxies at rest, and it stands. Whether a galaxy stays at rest is another question: in the full relativistic action it does not ([EWG1](../EWG1_extra_wave_around_a_galaxy/RESULT.md), by computation).

**Added 2026-12-25:** the proof is about RFM3's action. Since today another one is on record, with one term changed ([decision](../FTC2_the_whole_theory/CARLS_DECISION_2026-12-25_ANOTHER_ACTION_ON_RECORD.md)); for it this step rested on computer algebra and work by hand ([STA1](../../closure_2026_12_25/STA1_a_push_that_redshifts/RESULT.md)) until it was proved in Lean later the same day ([LCC8](../../closure_2026_12_25/LCC8_the_law_from_the_action_on_record/RESULT.md)).

Termination line: LCC2; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
