# WBM13 departures from the rules, and what to know about the order of work

1. **Order.** A was read first, then B, then the main row of C and D. The first look at what the strong pairs still follow (`wbm13_after.py`, `wbm13_partners.py`) was made before the rows of C and D were read. The rows were fixed in the rules and nothing in them was changed.
2. **Rows of C and D.** The eight rows share the main row's 96 made-up skies of their own case. "Half the spread" is taken over the main row and the eight rows together.
3. **Programs were not committed before the reading**, only the rules. Their tests on made-up skies (`fake` in `wbm13_weak.py`, `try` in `wbm13_strong.py`) were run before.
4. **The colour model was rewritten once** before the rules were fixed, because its first form did not fit the colours of bright and faint stars alike. An early sentence in the working notes, that colours ask for 1.05 times the hidden stars assumed before, was an average of unlike values (0.4 for bright stars, 1.4 for faint ones) and is not used.
5. **The planned order of the background work was changed** so that the rows in the rules came first; two cases outside the rules (`more` and `fewer` with all pairs) are for information only.
6. **The second program** replaced the row "another seed" by the rules' own wording as its sign of a double, and used 64 skies for main rows and 40 for the others. It was started before the first reading and saw none of it.
7. **`wbm13_cross.py`** (this reader on the second program's skies) was written after both results were known. It votes on nothing.
