# CLF1 departures from the frozen criteria

Criteria: `FROZEN_CRITERIA.md`, committed alone (a326f0f294) before any script. No line of it was moved.

**D1. Fewer mocks.** SYN15 used 160 mock skies per case. Here part B used 120 and parts C and D 40, set for speed before any fit of C or D was opened. The pass line (the planted signal comes back within the stated error) did not change.

**D2. At k = 1 the data of part C were not opened.** One of the four mocks fails there on both footings: with cut (ii) a planted signal of 1 comes back as 0.71 (canonical) and 0.72 (alt), because very few discs are covered. Control 7 forbids opening a fit whose mocks fail, so it stayed closed.
The word at k = 1 is NO POWER, from the mocks' own stated error: 0.55/error is 2.1 to 2.4, below the line of 3, and that ratio does not depend on what the data say. It cannot be RULED OUT, so rule 6's edge is not touched.

**D3. A calibration written after part C was seen.** At k = 2 the lines are met with little to spare (5.0 against a line of 5 on canonical, cut (ii), thickness 0.1), and planted signals come back a few per cent low there, which helps the word RULED OUT. So a signal of exactly 0.55 was planted 100 times at k = 2 and 3 and compared with the measured value (`clf1_fit_C*_calib_*.out`). It does not vote. It supports the word: none of the 100 came back as low as the real discs at either k; at k = 2 the data lie 5.5 to 6.2 scatters (canonical) and 5.7 to 6.4 (alt) below the planted value, at k = 3 8.1 or more.

**D4. The all-orders check first failed to run and its join still reported success.** A name was missing after an import, no case was solved, and the join passed because it had nothing to look at. Both were repaired: the join now fails unless all nine cases are there. No number came out of the first run.

**D4b. One false statement in the Lean twin compiled at first.** Its proof leaned on another false statement of the same file. The proof in `CLF1.lean` was made self-contained; now all 17 fail. No true statement changed.

**D5. The second program was changed in three places** (`second/cover.py`, `second/fitA.py`, both by SYN16's blind author): the output folder, the reading (own alone), and in the fit CLF1's two cuts on strong pulls, so that both programs answer the same question. Its pulls, depth draws, bends and likelihood are its author's.

**D6. Scope of "no earlier lane".** The criteria already name the sources: the family's end at lam = 1 is the record's own khronon-QUMOND (C5 without its screen), and the static family is Milgrom's (arXiv:0911.5464).

**D7. Added 2026-12-22, from the blind reader; missing here until now.** Section 7 of the criteria says that form B's own equation gives straight discs once the clock falls. The reader broke that (RESULT.md withdraws it). The criteria's list of ways it could break did not name this one, although MBF12, read before the freeze, already had the limit. And the comparison line for the reader's bend table (1 per cent) was written after both tables had been seen.

**D8. Added 2026-12-22, from CLF4.** The bends of parts B, C and D are those of a galaxy held in place. For a galaxy that is free to fall they do not apply; see the note at the top of RESULT.md.
