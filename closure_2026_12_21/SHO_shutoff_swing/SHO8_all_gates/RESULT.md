# SHO8: NO THEORY CAN SCORE 17 OF 17 UNDER THE CLAUSES AS WRITTEN; THE MOST IS 15

Accounting only. No gate word moves, no rule changes, nothing is adopted. Certificate `SHO8.lean`: 9 theorems, exit 0,
axioms propext, Classical.choice, Quot.sound. Twin `SHO8_MUTATE.lean`: 9 false variants, all 9 fail, exit 1, and the true
lemmas they use still compile.

## The argument

1. **G2 and G15 exclude each other.** Both are read from one wide-binary sample with one measured value g.
   - G2 passes only if A <= g <= U and g - 1 > 3 s.
   - G15 passes only if A - g >= 3 s and |g - 1| < 2 t.
   - The error s is at least 0.020 by the frozen floor, so G15 needs g below A while G2 needs g at or above A
     (`g2_g15_exclusive`). The theory being graded does not appear in either clause.
2. **G11a's clause is false for the numbers it names.** It asks for 0.90 F <= P with F = 0.56178, P = 0.43822
   (`g11a_clause_false`). F + P = 1, so the clause needs F <= 10/19 = 0.5263 (`g11a_needs`). F and P are fractions of a
   lens population. A new theory does not change them.
3. Hence no scorecard that respects the clauses has 17 passes (`no_seventeen`). At most 15 are possible
   (`at_most_fifteen`), and 15 is reached by an explicit scorecard (`fifteen_attained`).

## What is new against CLOSURE_V2

CLOSURE_V2 proves 14, taking "G0b never passes" as a hypothesis. This certificate leaves G0b, G10c and G16 free, so it holds
even if a new action derives G0b's amplitude and the missing data arrive. It also proves the G2 / G15 exclusion from the
two clauses instead of assuming it.

## Which open gates a new theory could move

| gate | what decides it | can a new derivation move it |
|---|---|---|
| G0b | a proof that the action fixes the flux amplitude | **yes, the only one** (lane SHO6) |
| G2, G15 | one future wide-binary sample; at most one of the two can pass | no |
| G10c | 12 resolved gas-rich dwarfs (10 or 11 exist) and a measured distance | no |
| G11a | the population fractions F and P | no; only a change of the clause |
| G16 | a blind independent pulsar sample and an equation for the halo's shape | partly (the shape equation) |

kappa = 1/2 is not one of the 17 gates. Deriving it would not change the tally.

## Limits

- The clauses are inputs, copied from `deepseek_push/AGENTS_2026_12_18_FULL_CLOSURE/CLOSING_AUDIT_6rows.md` (sections 2, 4, 5)
  and `qwen_4_push/AGENTS_2026_12_12/QW13_DR5_PREREG/DECISION_TABLE.md`. The adopted table has no G2 PASS cell at all; the
  pre-registered one does, and it is the more generous reading used here.
- Changing a clause is Carl's decision. This result does not recommend one.
