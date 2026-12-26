# LCC8 result: the law of galaxies follows from the whole action now on record, proved in Lean

*(26 December: the action on record has another clock since, without lam, [decision](../../closure_2026_12_24/FTC2_the_whole_theory/CARLS_DECISION_2026-12-26_EVEN_CLOCK_ON_RECORD.md). These statements hold for every lam, 0 too. At rest the new action is this one with lam = 0, because its helper field is then zero; that step was by hand, [OWH14](../OWH14_the_action_on_record_with_the_even_clock/RESULT.md), E4, and is proved since: [LCC12](../../closure_2026_12_26/LCC12_the_open_proofs_for_the_action_on_record/RESULT.md), E1 and E2, where nothing drags the frame along.)*

2026-12-25. **Word: PROVED.** V1 to V9 hold exactly as [frozen](LCC8_Statement.lean) in 8224c233da, before any proof. **Information only: adopts nothing, moves no gate word.** kappa = 1/2 and 5.41 are FITTED; the statements hold for every G > 0 and a0 > 0, so for both footings alike, never pooled. No data were read.

The chain in Lean now runs, for matter at rest, **from the action on record itself: whole action -> slow action -> law of galaxies**, for a body of any shape, with no form of the metric assumed. Until today the first step was proved for the action on record before, RFM3's ([LCC2](../../closure_2026_12_24/LCC2_from_the_relativistic_action/RESULT.md)).

**In plain words.** The term that was changed today is far too small to be felt in a galaxy. So the law stays, and now that is proved and no longer a calculation by hand. Where gravity is strong the term does show. There it makes two things exact that were only nearly true before: the push starts on calm charge and on nothing else, and at rest push and pull are the same to the last digit.

## What is proved

| | in words | file |
|---|---|---|
| V1 | the changed term from its definition, in any space-time: the clock's acceleration is the slope of ln N along the slice, D_m y + y a_m = D_m(N y)/N, and that is the electric part of a potential y n_m | [Clock](LCC8_Clock.lean) |
| V2 | what it is for fields at rest; sqrt(-g) = N sqrt(h) | same |
| V3 | varying Q makes N kap the same everywhere (before: kap) | same |
| **V4** | **the slow limit** of the action on record is LCC2's slow action, all ten parts of the metric free | [Limit](LCC8_Limit.lean) |
| **V5** | **the law of galaxies from the whole action on record,** eps included. A body is at rest if the limit of the change of the whole action does not change to first order; the slow action is not named | same |
| V6 | V5 is not empty: every solution of LCC1 is such a body, and there is one for every pull g at or above the edge with eps (a0 + g) < g, felt at every place but its centre | same |
| **V7** | **exact, no limit:** the flux starts on calm charge and on nothing else (but for the even part nu that an expanding universe adds); the clock's rate does not stand in its law | [Exact](LCC8_Exact.lean) |
| **V8** | **exact, no limit: push = pull.** Where calm charge rests, (1 + u) times the pull is a0 E(D), at any strength of gravity | same |
| V9 | a moving bit has the same slow limit as before, so its path is X'' = -grad Phi - f grad y | [Path](LCC8_Path.lean) |

**Five altered statements are proved false** ([False](LCC8_False.lean)): that this is RFM3's action under another name; V7 for RFM3's action; V8 for RFM3's action; that kap itself is the same everywhere; that all matter, calm charge too, is the source of the law.

In RFM3's action the clock's rate stands in the flux's law, and by [STA1](../STA1_a_push_that_redshifts/RESULT.md)'s work by hand that is how the clock could gain by running uneven. V7 proves that it no longer stands there. That the illness is gone is not proved here.

## Checks

- [build.py](build.py) compiled LCC1, LCC2 and LCC8 from source in an empty folder: 31 of 31 files, no hole ([build.out](build.out)).
- 16 of 16 printed theorems rest on Lean's three standard axioms alone.
- 6 of 6 wrong proofs refused, and a planted hole was seen ([MUTATE](LCC8_MUTATE.lean)).
- The frozen text was changed in six places, one at a time, in a copy. Each time the proof it should break was refused.
- The definitions gave the known answers, 11 of 11 ([out](lcc8_known.out)): Rindler, Schwarzschild, de Sitter, STA1's own form of the push, strong gravity. With the new term at half strength 3 fail ([out](lcc8_known_MUTATE.out)).
- An independent reader held the statement against the record page before it was frozen: no wrong formula, three comments that said too much, put right.

## What this does not say

- **Not that the theory is right.** Nothing here touches kappa, 5.41, the threshold, eps, K, q or 900 km/s. The three failures on record stand: small satellites, the Milky Way, galaxies in clusters.
- **It does not speak for the new term.** RFM3's action gives the same law by the same steps (LCC2). Any action that differs from it by terms as small as this one would.
- **Not that the action is stable.** That rests on STA1's two programs and on gate G8's ([CRD1 A2](../../closure_2026_12_24/CRD1_card_of_the_calm_charge_form/RESULT_A2_G8.md)), not on Lean. A proof for small ripples in this action is still to be done.
- **It is a limit of the action, not of its solutions.** That exact solutions lie near the slow ones is not proved.
- **Fields at rest,** and an isolated body in V5 (nu = 0, Lambda = 0). The expanding universe, small ripples and gravity waves (LCC3 to LCC6) are proved for RFM3's action only.
- **V7 and V8 are two of the exact equations.** Gravity's own are not solved, so there is no exact law of galaxies here. V8 needs a clock at rest with the body.
- **Lean checks the proofs, not the reading.** `act` in the statement was written by hand from the [record page](../../closure_2026_12_24/FTC2_the_whole_theory/THE_WHOLE_THEORY.md); its comment lists what is solved out or given. Whoever doubts it should compare those lines.
- **What is old:** that a clock's acceleration is the slope of ln N, and the electric form of the term, are textbook.

Against the criteria: no frozen file was changed, and nothing was left out. Added to them: the test with six changed texts. Expected before: 0.85 to 0.95 for each; all nine hold.

Termination line: LCC8; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
