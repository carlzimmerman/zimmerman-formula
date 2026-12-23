# KTP1 amendment A4: row R4 used the wrong escape speed; its worlds are run again

2026-12-22, about 22:25 EST. Committed alone, before any mended R4 world of this lane was run. Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled.

**This amendment is not blind. It changes the word, and its author knows which way.** The grader ran at 22:18 on the worlds of A3 and said **FLOOR GONE on both footings**. One row did that, R4 (merging pairs): 4.50 / 4.17 / 4.60 at mu_K 0, the window and 2 (canonical), 4.12 / 4.55 / 4.17 (alt). Every other voting row reads 5.54 or more. That first output is kept as `ktp1_grade_R4_first.out`.

**The fault.** The criteria take out a galaxy that comes within a tenth of a heavier one's halo radius "with less than its escape speed". `ktp1_move2.c` (and `ktp1_move.c` before it) tested v^2 < 2 G M(<d) / (d + 5 kpc). That counts only the mass inside d. The true escape speed of the halo used here (concentration 9, mass out to 6 radii) is 1.9 times higher at a tenth of the halo radius and 3.5 times at a fiftieth.

**How it was found, by two readers who did not know this grade.**
- The blind program, written from the criteria alone, took the escape speed of the halo. Its R4 differs from mine by up to 0.22 in P. By section 9 such a difference has to be explained.
- The attack reader named the line and its effect at 22:15, before the grader ran. The reader also ran three mended worlds with one kick: S 6.55 and 6.44 (canonical, mu_K 0 and 2) and 6.56 (alt, 0). These numbers are known to the author of this page.

**The mend.**
1. In `merge_near` the escape speed is that of the halo's own mass, from d to infinity: v^2 = 2 G M / R times [ln(1 + 9x)/x - ln(55)/6 + m(54)/6] / m(9), x = d/R, m(y) = ln(1 + y) - y/(1 + y). Radius limit, choice of the heavier one, "in both runs": unchanged.
2. R4 is run again in all voting worlds, two kicks each as in A3. The first R4 worlds are kept outside git and do not count.
3. The 10 km/s kick moved P by 0.054 at mu_K 0 (canonical). By A1, point 4, it votes; its missing worlds (window, and all of alt) are run too.
4. Nothing else changes: score, lines, words, marks.
5. RESULT.md has to say near its top that the first grade was FLOOR GONE, why, and that this mend was made after seeing it.

KTP1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
