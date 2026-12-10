# NGX1 DEPARTURES (each written before the step it changes was run)

Numbers seen before these were written: only K0-type smoke values of form B (R1 0.056047 / 0.055826, R5 -0.5066 /
-0.5449, R7 -0.6466 / -0.0031 / -0.0685 / +0.0171, alt anchor predicted 1.1940) and form B's matched-y differential
(-0.453 +- 0.047 canonical, -0.471 +- 0.047 alt, 1,298 / 1,356 SPARC points from 139 / 143 galaxies). No member other
than form B and form B's own spline s(l) had been graded.

**D1 (K1 planting).** The criteria plant "HUD Delta" in R5 and R6 only, but the K1 pass rule asks for "all rows",
and R7's HUD rows are HUD Delta too. K1 plants all three HUD row sets (R5, R6 and R7's 105 table HUD rows) with
Delta := log10(nu_M*(y_M*) / nu_B(y_B)) + N(0, 0.05). M* is chosen among members passing {R1, R2, R3} AND R7's four
SPARC words (all, faint, gasrich, rms), lowest R1 rms; otherwise K1 would fail for a reason it does not test.

**D2 (K-INV statement corrected).** The criteria call the matched-y differential "exactly invariant" under any nu(y)
at fixed Upsilon. That holds row by row (a HUD row and a SPARC point at the same y move by the same
log10(nu_B/nu_m)), not for the medians: the shift varies with y inside the HUD range, so the medians move slightly.
K-INV is therefore: (a) the per-pair identity (D' - r') = (D - r) at equal y to 1e-12 for three unrelated members
(gates the word); (b) the differential's actual movement under the same three members, printed (information).

**D3 (flip of the HUD rows, computed exactly).** The HUD rows enter R5, R6 and R7's line word additively in X, so
instead of bisection the flip shift is computed exactly: for every member that passes every non-HUD requirement
(R1, R2, R3, R4 and R7's four SPARC words), X_need = max(-0.10 - med R5, -0.10 - med R6, line105 - med R7);
X_flip = the minimum over those members (parametric grid and every spline-search optimum and start point).

**D4 (sub-set searches).** The spline sub-set searches ({R1..R4} and "R1 removed") run on variant E0 only (R2-R4 do
not depend on the galaxy EFE variant); the full-set searches run on E0, E-A and E-B.
