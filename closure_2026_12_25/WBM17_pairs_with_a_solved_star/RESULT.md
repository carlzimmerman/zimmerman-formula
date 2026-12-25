# WBM17: wide pairs in which Gaia has solved the companion of one star

**CANNOT TELL, in both programs.** 4,597 wide pairs that no earlier lane had read. They lean towards Newton and away from the law's full boost, but not firmly, and the lean does not pass every gate.

Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* are FITTED. "The law" is the law of gravity without form B's screening. Form B predicts Newton for wide pairs, so a Newton reading is no win for it. Canonical and alt are never pooled.

## The numbers

beta is the share of the law's boost: 0 = Newton, 1 = the law. Orbit shapes are fitted to these pairs (why: below).

| | canonical | alt |
|---|---|---|
| **blind second program** | **0.28** | **0.31** |
| errors from Newton / from the law | 1.0 / 2.3 | 1.4 / 2.8 |
| **first program, mended after the fact** | **0.39** | **0.36** |
| errors from Newton / from the law | 1.8 / 2.4 | 1.3 / 2.7 |

By distance alone all four say LEANS NEWTON. The rules allow no stronger word once shapes had to be fitted.

## Why the word is still CANNOT TELL

- **First program:** its frozen reading gave 0.92 on canonical and 0.06 on alt. That jump was a **fault of the program**: its comparison spreads came from too few random draws (`ADDENDUM_B.md`). The mend came after the answers had been seen, so it cannot give the word.
- **Second program:** gate G4 fails (2.5 and 2.9 errors; line 2.5). Strong pairs, where Newton and the law agree, should not care how large their errors are; those with small errors are 5 to 7 per cent slower than the skies say. The first program sees the same at 1.8 errors on both footings, which passes. In the far half alone it fails there too (2.6 and 3.3).

## What is new here

1. **A separate set of pairs.** Earlier lanes threw these pairs out. (WBM7's 27,316 other unused pairs failed their own check.) For a solved star Gaia's main table gives the motion of the double's centre. That was checked on distances only: both stars of a pair agree within their errors at every orbital period.
2. **These pairs have other orbit shapes than ordinary ones.** At 2 to 4.5 thousand au they are clearly rounder (alpha 0.78 and 0.84 in the two programs; ordinary pairs 1.60), and their speeds point less along the line between the stars. Both programs find it (chance 0.001 or less that ordinary shapes hold).
3. **The shapes move the answer by 0.3 to 0.4.** With ordinary shapes both programs sit on Newton (0.06 / 0.06 mended, -0.10 / -0.04 blind) and 4 to 5 errors from the law. **Those numbers may not be quoted as the result:** the pairs' own directions rule those shapes out.

## What it hangs on

- **Near and far differ:** near pairs read 0.7 in the mended first program and 0.3 in the second (ordinary shapes); far pairs 0.1 to 0.2, and -0.4 to -0.3. By about 1.7 errors in the second.
- **The first program's rows** (mended): 5 of 10 LEANS NEWTON, 2 FAVOURS NEWTON, 3 CANNOT TELL. None goes to the boost.
- **Known answers** come back within 0.1 in both programs.
- About 0.2 of the pairs seem to hold one more hidden star, although one star is already solved.
- All speeds run 3 to 7 per cent above the masses used; the free scale takes it up.

## What may not be quoted

- "3.7 errors from the law" or any other distance of the first program's first two passes (`wbm17_read.out`, `wbm17_read_own.out`): their errors leave out the fault.
- The mended numbers without "after the fact".
- The ordinary-shape numbers of either program as a verdict.

## What would settle it

The comparison stars (WBM16), whose visit data is still coming in, test where the error sizes and hidden stars go wrong. More pairs of this kind need Gaia's next release.

## Files

`FROZEN_CRITERIA.md` (rules, committed alone first), `ADDENDUM_A.md` (how the shapes are fitted), `ADDENDUM_B.md` (the fault and its mend), `DEPARTURES.md` (choices and slips), `wbm17_*.py/.sh/.out` (first program), `second_program/` (blind second program, written from the rules alone; its own list has 4,677 pairs).
