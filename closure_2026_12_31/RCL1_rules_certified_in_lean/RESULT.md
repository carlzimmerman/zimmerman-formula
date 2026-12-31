# RCL1: the rules that passed the final check, certified in Lean

2026-12-31. **Answer: the mathematics of the rules is now in Lean, 36 theorems, all accepted, nothing assumed beyond Lean's three standard axioms. It certifies what follows from the rules as written. It does not certify that the rules are true of nature, and it is not a complete theory of gravity.**

The rules are the page [RULES.md](../../closure_2026_12_29/LTF1_the_final_check/RULES.md) of LTF1: the law of LTS3 as two independent programs ran it, both sets (P and J) graded a clean pass. The law at rest was certified the day before in [GC1](../../closure_2026_12_30/GC1_gravity_certificate/README.md), which says of itself that the motion of the cold part remains uncertified. This lane writes down that part: the push, the wall, who may join what, the meetings and set J's shape.

## How to check it

    python3 -B closure_2026_12_31/RCL1_rules_certified_in_lean/check.py
    python3 -B closure_2026_12_31/RCL1_rules_certified_in_lean/mutate.py

The first compiles [Rules.lean](Rules.lean) with the Lean toolchain and the Mathlib build of `fable_independent_2026/lean_2026` and lists the axioms each theorem rests on ([check.out](check.out): PASS, 36 of 36 audited, `propext`, `Classical.choice`, `Quot.sound` only, no `sorry`). The second alters one rule or number at a time and asks Lean again ([mutate.out](mutate.out): all 10 altered copies rejected). The 21 warnings are old tactic names and unused fallbacks; they do not touch the proofs.

## What is proved

| Part of the page | Proved in Lean |
|---|---|
| The curve D = E/(1+E) + eps E (sections 2, 5) | The written-out root lies on the curve, is never negative, and is the only such pull (`curve_root`, `root_nonneg`, `root_unique`); the curve rises strictly. With eps = 0 it is the law of form B, g (1 + E) = E^2 (`formB_at_zero_eps`); the floor D0 meets it at E1 = D0/(1 - D0) (`floor_meets_curve`) |
| The push E(D) (section 2) | Nil up to the floor, never negative, no jump at the floor, never above the law's root, and on the curve where the root is the smaller of the two |
| The wall S (section 2) | Between 0 and 1; nil below half the floor; whole from the floor up; the page's polynomial in between; its slope is the page's 12 t (1 - t)/D0 (`wall_slope`), at most 3/D0 |
| Who may join what (section 3) | Every bit may join exactly one of the two halos, never both, never neither |
| Meetings (section 4) | Settling and breaking keep the books: motion before = motion after + height paid + lost warmth, the warmth never negative (`heal_books`, `break_books`); breaking happens exactly when the new speed is real; no meeting speeds a pair up; two bits of the same weight keep their summed velocity; the odds are odds, and two short steps give the odds of the long one (`odds_add`), so the rule does not hang on how time is cut |
| Set J's shape (section 6) | A fresh shape has no shape energy; for a proper shape the energy is never negative; a pure turning leaves a fresh shape as it is |
| The page's numbers | 0 < eps < D0 < 1 and b > 0, as the theorems (and GC1) ask; the edge E1 is 0.08 to one part in a million; the wall's strongest push back, 3 b/D0, lies between 3.04 and 3.05 a0 |

## What is not proved here

- **That nature obeys the rules.** Lean can not say that. LTF1's clean pass is a statement about runs of two programs, and it rests on fitted numbers.
- **That the rules follow from one action.** They are input, set by hand. The energy F of section 2 as an integral over space, and the claim that the acceleration is its exact slope, are not in this file (the programs check them by numbers, C1). The same holds for set J's force as the exact partner of its flow (C4).
- **That the programs obey the page.** Nothing here reads a program.
- Not written down: "at rest", "held" and its repeated count, the choices inside rules 3, 5, 6, 7 and 8, meetings with the cluster's charge (there the bit takes half of the change and the cluster is not changed, so `meeting_keeps_momentum` speaks of two bits of the galaxy only), the tables of section 5, the bodies and the orbits.
- The derivation of the law at rest keeps its open steps (S12d, S14b, S18 of the derivation spine). This file does not use them and does not close them.

## Limits of the altered copies

A rejected copy shows that the proofs lean on the rule as written. Lean's refusal alone does not prove the altered statement false. Each of the ten is false by a short sum of its own, not done in Lean: a wall of t^2 (3 - t) is 2 at the floor, not 1; odds of x/(1+x) give 2/3 for two steps of 1 where the product rule gives 3/4; a fresh shape with q + 1 has energy 1/2.

RCL1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.
