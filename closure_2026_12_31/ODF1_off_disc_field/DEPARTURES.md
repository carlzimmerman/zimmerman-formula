# ODF1 departures

**D1 (pre-result, written before K5 was run and before any Milky Way number was seen).** The record's solver (PSR1's
`solve`) has mu(x) = x/(1+x) with no eps term. So K5, the second program, compares it with my solver run with eps = 0
(like with like); the same comparison with my frozen eps = 0.003 is printed beside as information. The frozen table keeps
eps = 0.003 (section 1 of the page).

**D2 (pre-result, wording).** K6's frozen line "for the round Plummer sphere it equals the analytic value to 1e-6" is read
as a test of the frozen projection formula fed with the analytic round field (that is what can be exact); the same value
through the solved grid field is printed beside as information (it is limited by the grid, not by the formula). Fixed in
the program before its first run.

**D3 (after K4's canonical number was seen, information only).** K4 passed on canonical at 9.4e-3 against the line 1e-2,
close to it. `odf1_k4_where.py` was written after that to say where the largest change sits; it recomputes both grids
and moves no word. POST_HOC as a program, no line changed.
