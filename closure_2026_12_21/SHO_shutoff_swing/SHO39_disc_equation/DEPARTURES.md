# SHO39: departures from the frozen rules, and slips (2026-12-21)

Rules: `../ADDENDUM_A12.md` and `../ADDENDUM_A13.md` (05904e98f7, committed alone before the opening).

1. **Random gas motion was counted twice** for seven galaxies of set A (three in B, one in X) whose published curves already contain the correction. Found from the papers and fixed before the opening (`s39_ord.py`, `ordfix`, stated in A13). It moved the sizes on set A by 0.02 or less.
2. **Two commands that named a closed set were stopped before A13 was committed** (a finalists run on B, a printout of words on X). Neither ran, and nothing of B or X was seen. The opening ran once, after the commit.
3. **Set X came out empty in the one-time run.** The committed scripts drop points without a resolution statement by default, and set X consists of such points. `s39_x.py` was written after the opening: same quantities, same frozen finalists, no beam correction, since none is stated. Set X decides nothing.
4. **"Total errors" of A12, part 1.** SHO38's budget is used: 0.28 in all, 0.21 of it from resampling, so 0.19 is added in square to the resampling error. On set B alone A beyond two lengths is then 2.9 errors from zero, just short of the 3 that NOT DAMPED asks for.
5. **The second person.** A13 names `D2_independent_repeat`. A new person repeated the numbers on set B in `R1_independent`, starting from D2's code and not from the lead's.
6. **Added after the opening, deciding nothing:** `s39_words.py` (works out every word from the stored numbers), the Lean file `SHO39_settle.lean`, and the lanes R1 to R6 listed in `BRIEF2.md`. None of them fits anything new to the speeds of set B.
7. **Two statements made during the search were wrong and are withdrawn:** that the inner signal comes only from discs seen nearly edge-on (H1 failed on set B), and that a hollow round cloud beats the settling rule (true on set A, fragile on set B).
8. **R7 was written after the opening of set B, on set A only.** It scored 137 more rules of the same family there and found the tipped cloud. Its one test on set B is lane `../SHO40_tipped_cloud`, with its own criteria committed alone first (187f32acee). So set B has been opened twice in all, for four rules.
9. **`TRIALS.tsv` was rebuilt at the end** with the lanes R2 to R7. `s39_trials.py` now writes an empty cell where a lane left one; before, it stopped on it. No number changed.
10. **The word for the settling rule is taken by the letter from the lead's fit.** The second person's first run would read NOT FOUND by the same letter (one leftover at 2.2 errors, limit 2). Both are stated in `RESULT.md`.
11. **`s39_class.py` was written at the very end**, after the independent check of this lane's result asked for the controls to be shown. It splits stored gains by the sharpness of the curves and refits nothing. It decides nothing.
12. **Two printouts are missing.** `open/final_X.out` holds only an error (set X was empty, see 3; its numbers are in `open/x_beside.out`), and `open/beside_X.out` says "too few galaxies" for the same reason.
