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

**D5 (MUTATE power; written before K1 or any MUTATE run).** The frozen MUTATE flips the sign of the transfer term.
On planted rows D = log10(nu_M*/nu_B) it grades a member m at D + log10(nu_m/nu_B) instead of log10(nu_M*/nu_m).
Any M* passing G1/G3 is a fast-transition member, and at the HUDs' y (0.01-0.07) fast transitions sit within
~0.04 dex of form B (by hand: nu_beta=3(0.03) = 5.77 vs nu_B 6.29), so the flipped rows still clear the -0.10 line
and the sign flip has almost no power here. It is still run and printed (information). The GATING mutation is
MUTATE-U: an a0 units slip in the galaxy rows (the member read at y_B / (10 f) instead of y_B / f, env
NGX1_MUTATE=U); K1 under MUTATE-U must FAIL.

**D6 (POST HOC, after K1 ran: K1 has no M*).** K1 as frozen picks M* among members passing {R1, R2, R3} and R7's
four SPARC words. On the parametric grid NONE exists on either footing (R1-passing members have Q2 >= 1.68e-26;
Q2-passing members have R1 rms >= 0.0765). So K1 FAILS as frozen and, by section 6, the word is printed NOT
CERTIFIED. As information only, K1' re-runs the machinery check with M* chosen among members passing R1 and R7's
four SPARC words (lowest R1 rms), the search graded on {R1, R4, R5, R6, R7}; MUTATE-U and the sign flip are re-run
on K1'. K1' cannot change the certification; it shows whether the search recovers a planted member at all.

**D7 (POST HOC, requested by the parent session on Carl's lane after D6; written before any reading of the sets it
defines).** Seen before writing: the Cassini-included spline starts (T 4.2-13.5) and the grid's SPARC-vs-Cassini split
(D6). A NO-GO carried by the Solar System rows is D7c's known unscreened result and says nothing new about the lane's
question (binaries vs HUDs vs SPARC). So the HEADLINE word is moved to:
- **Set A** = {R1, R4, R5, R6, R7} (G1/G3 dropped; any member must still be screened in the Solar System, as form B
  is; D7c's scope note), with R4 = RAW2 raw; **Set A'** the same with R4' (Arm A band).
- **Set B (form B's own screen on every row):** the record's screen (L* 24 pc) acts below ~24 pc; the wide binaries
  (2-30 kAU = 0.01-0.15 pc) sit 160-2,400x inside it, so every member reads Newtonian there (the record's screened
  gamma_v - 1 = 8.1e-6, LAW_REGRADE G2 row), G1/G3 pass for every member as they do for form B, and the galaxy rows
  (kpc) are untouched. Set B = {R1, R5, R6, R7} with R4 fixed at gamma = 1 + 8.1e-6 against RAW2 raw (and Arm A).
Same word rules, T_min, words per footing and variant. Spline searches for A (E0, E-A, E-B), A' (E0) and B (E0, E-A,
E-B), S and S+, both footings, 8 starts each; the grid covers all. The Cassini-included set P keeps its word, printed
beside. The control certification (K1 as frozen FAILED, K2 alt FAILED) applies unchanged to every set.

**D8 (crash; numerical guard only).** Both search processes stopped on `OverflowError: math range error` in
unpack(): Powell's bracketing step sent the log-f coordinate to |x| ~ 1e3 and math.exp overflowed. The argument is now
clipped to [-50, 50] (the sigmoid is already 0 or 1 to machine precision there), so no graded definition changes. The
main search resumed from its checkpoints and finished; in D7 only start 7 of (S+, alt, B, E-A) was unfinished and is
re-run alone. A start in progress at a crash is lost and re-run from its own seed (deterministic).
