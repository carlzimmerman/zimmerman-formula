# Carl's decision, 2026-12-27: the scorecard's row 35 reads FAILS for the Milky Way's faintest satellites

**Decision.** From 27 December 2026 row 35 of the scorecard (`closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md`) reads **FAILS** on
both footings. The word is that of the Milky Way's ultra-faint satellites. The bright dwarfs of Andromeda, which share the row, keep
NO POWER, and the row says so. This replaces the decision of 14 November, which had set the whole row to NO POWER.

**What it rests on.** Lane DSB2 (`RESULT.md`, in this folder). NO POWER was the word of DSB1, the blind program with a full budget of
systematic errors. That program had left out the short-range stiffness that form B's own action carries (L* = 25 pc). With the stiffness
in, and the same budget, rows and seeds, the stars of the ultra-faints move as if pulled harder than form B says:

| footing | measured minus form B, dex in the pull, median [95 per cent] | word |
|---|---|---|
| canonical | +1.18 [+0.39, +2.05] | B FAILS HIGH |
| alt | +1.18 [+0.38, +2.02] | B FAILS HIGH |

Three other lengths for the stiffness and five other ways of treating the satellites give the same word on both footings.

**How firm it is.**

- It is not blind. The miss with measurement errors only was known before DSB2's rules were written.
- One program computed it with the full budget. There is no second one.
- The scorecard's rule of 13 November turns a fail that a blind build does not confirm into DEPENDS ON AN UNTESTED ASSUMPTION. No blind
  build has tested these satellites with the stiffness in. DSB1 is blind, but it graded the law without it, so it neither confirms nor
  contradicts this fail. The row now stands like row 20, the outer cluster shear, which also reads FAILS without a blind build.
- The fail needs the stiffness: without it the budget leaves NO POWER. But gate G6 passes with it, on star clusters of the same size as
  these satellites. Form B cannot have the one without the other.

**What could change it.** A second, blind program with the stiffness in that does not find the fail. Then the rule of 13 November applies.

**Counts of the 45 rows.** Canonical: NO POWER 9 to 8, FAILS 3 to 4. Alt: NO POWER 10 to 9, FAILS 4 to 5. The other words keep their counts.

**What does not move.** The card of 17 gates has no gate on these satellites. It stays at 9 PASS / 5 FAILS / 3 NOT DECIDED on each footing,
with a reachable maximum of 11/17. No lane's label or number changes. No published paper is edited: version 1.24 of the flagship paper says
already that the faintest satellites fail form B, and PAPER72, which gives NO POWER for this row, changes only by a new version, which needs
a dated decision of its own. `README.md` and the website are not edited.

**Order of events.** DSB2's rules were committed before its program. Its result was known when this decision was taken. This file is
committed alone, before the scorecard is changed.

kappa = 1/2, 5.41 and L* FITTED; footings never pooled; nothing here says the data favour the framework.
