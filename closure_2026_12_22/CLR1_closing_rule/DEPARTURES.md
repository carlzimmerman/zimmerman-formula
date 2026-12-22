# CLR1_closing_rule departures

**D1, 2026-12-22, before DOR1 had a RESULT.md on disk.** By the letter of section 4, word 2 needs only that DOR1 "does not name" a reopened road, which is also true if DOR1 has not reported at all. That would let a missing lane count as good news. The program is stricter: with word A at NO EQUATION and DOR1 NOT IN, it prints NOT FINISHED. This can only take a closing word away, never give one.

**Checks run before any bound lane was read into the program:** `clr1_rule_test.out` (13,440 combinations for A and the closing word, 100 for B, 24 for C, each exactly one word, no faults, exit 0) and `clr1_rule_test_MUTATE.out` (NOT IN read as SHUT: 4,580 faults, exit 1).
