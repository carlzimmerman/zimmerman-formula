# FPP2 departure D1 (POST RESULT for O6a; committed alone before fpp2_d1.py is run)

**What was seen.** The frozen O6a run (200 kpc box, 128^3, zero-padded FFT) gives R6 = |F_net| / |F_on_A| = 0.0208
canonical / 0.0220 alt, above the frozen line 0.01, with the Newton floor at 9e-14. By the frozen rule O6a reads
**CLOSED**. That word stands as printed.

**Why a check is needed.** The frozen control KN0 measures only the antisymmetry of the Newtonian kernel, which is exact
on the grid; it cannot see phantom density lost outside the box. The phantom inside the box is 14.3 / 15.7 x M_A, and in
the deep regime rho_ph falls only as r^-2, so a cut at the box edge can leave a spurious net force. QUMOND (which O6a equals
at Newtonian order) conserves momentum analytically, so a nonzero R6 is either a real defect of the prescription or a
grader artefact. This was not foreseen in the criteria: my control was inadequate.

**D1 (frozen now, before its number).** F_net = -int rho_ph g_N d^3x (Newton's third law between phantom and baryons),
with g_N analytic for the two Plummer spheres. Integrate over nested cubes of side 200, 400, ..., 12800 kpc (128^3 each,
inner cube masked; 192^3 for the first), both footings. Reading:
- **D1 ARTEFACT** if the cumulative R6 falls below 0.01 by the largest cube and keeps falling;
- **D1 REAL** if it stays above 0.01 and is stable (changes < 10 % over the last two cubes);
- **D1 UNDECIDED** otherwise.
Also printed: the box-only value at 128^3 and 192^3 (resolution check against the FFT number).

D1 changes no frozen word. It is printed beside O6a's word, as the record does with post-result readings.
