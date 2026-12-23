# OLR1 departures

1. **Tries per place** went up from 80 to 800 before any light was read: with 80, 463 of KWH2's lenses lacked some of their places. Now one lens lacks up to three.
2. **Check (d) counts lenses**, as frozen. My first version counted missing places.
3. **Check (b), DECADE, fails by a little:** one of 44 voting rings differs by 3.1 errors between plain places and the lane's old random points (line 2.5). KiDS's largest is 2.5, on the line.
4. **Check (b), scores.** Every least score that carries a word or the later count moves by less than 0.5 on plain places (largest 0.29, KWH3's sum). Single settings move more: 14 of KWH1's 84 weakest rows and 15 of KWH2's 72 scores at theta 0.5 by over 0.5 (largest 1.35, at a score near 1, and 0.78). So the choice of random points alone is worth a few tenths of an error in these lanes, about as much as the repair.
5. **WFI lanes.** WFI7's KiDS list and WFI21's DECADE list have their own 60 places per lens (exact). WFI7's shorter DECADE list, which WFI16 and WFI17 read, takes the light round the places by class and colour from WFI21's list, and WFI17 (its KiDS sums come from WFI11's blind program) by class.
6. **WFI19 was not on my list and should have been.** It reads no far light itself, but it takes WFI17's factor, which does. Found when that factor moved. Its program was run in the copy with the new factors (1.27, 1.16, 1.07 for 1.14, 1.04, 0.97; mean 1.17 for 1.05), nothing else changed.
7. **OPR9** checks its light sums against sums typed in by hand. Two of these lines read FAIL on its published page already (rounding), so the program ends with an error code; they read FAIL here too. Its words are printed all the same.
8. **LGL1's side rows** that take other lens cuts ("nothing within 0.7 dex", which has 9,017 lenses) keep their old random points. They have no vote.
9. **MELT** fails at its first gate, which is not about light. Only its light table was run again.
10. The light of the places inside 216 kpc is nothing within its errors on both skies, as expected; the repair adds their noise there too.
11. **CLF5's joint step** takes the milder of two programs. In the repaired tree the second program's own repaired scores were put beside mine only after its report was in. My unmixed words are in `olr1_table.out` as "main program", its own in `second_program/RESULT_SECOND.md`.
12. **The second program looked at a second draw of places** after its scores were seen. It says so itself; that draw gives no word. It is quoted because it shows how far chance goes.
13. **The closing page's rule was run once more** (`olr1_close.py`) because CLF5 votes in it. That was not in my criteria. The page's cut-off has passed, so this changes no vote.
14. **WFI20 and the last step of WFI21** run WFI19's sum again with a better way of making halos lighter. They take the same factor from WFI17, so they were rerun too, after the first draft of the result page. My first run of WFI21's step read the wrong folder of tables; the check against its published numbers caught it, and it was repeated.
