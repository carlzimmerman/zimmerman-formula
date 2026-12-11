# V4K2 departures from FROZEN_CRITERIA.md

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.

1. **Numbers MUTATE.** The criteria said that T_V x 1e3 "must move the G2/G6 words".
   - What moved: the G1 word (PASSES -> FAILS on both footings) and the Arm A gamma (1.016 -> 1.198 canonical,
     1.048 -> 1.268 alt).
   - What did not move: the G2 word, because gamma jumps across the narrow band rather than landing in it. The G6
     words did not move either: Pal 4 stays at the law.
   - Grading: the MUTATE bites on the harness (the gated numbers respond to T_V), not on those two words. It is
     reported as such and changes no word. No re-run with a different factor was made.
2. **Lean twins.** The first build's M1 twin failed for the wrong reason (missing tactic, then missing real-number
   imports). The twins' imports were set to the main file's targeted imports. The planted claims are unchanged.
   The final build shows each twin failing on its planted claim (`v4k2_lean_twins.out`).
3. **The criteria name sum = 9 and tau = 1/4 as twins.** These are what was built. No other departure.
4. **Output name collision (case-insensitive disk).** The Lean twin log was first named `v4k2_mutate.out`, which
   overwrote the numbers MUTATE's `v4k2_MUTATE.out`. The Lean log was renamed `v4k2_lean_twins.out`, and both were
   regenerated. The numbers MUTATE was re-run once and gave the same words and numbers as the first run, which had
   been read before the overwrite (`v4k2_MUTATE.json` was intact throughout).
