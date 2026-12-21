# ARX1 FROZEN CRITERIA: new arXiv papers against form B's own numbers

2026-12-21. Committed before the script of this lane exists. Information only; fills no row; adopts nothing; no gate word moves.
kappa = 1/2, 5.41 and L* FITTED. Footings canonical (a0 = 9.36e-11) / alt (1.13e-10) never pooled. Rule 6 stays ADOPTED.
**Not blind:** the abstracts, and the tables of 2612.00076, 2612.30738 and 2611.02653, were read before this file.

## Search
arXiv API, 24 queries, 136 papers (2026-08-01 to 12-21), plus 1,982 titles of one astro-ph feed (2026-11-26 to 12-21). Kept: papers no .md
file of the repository mentions and that give a number form B also gives, or that change the standing of a test form B faces.

## Words, one per paper and footing
d = distance of the paper's value to form B's band in the paper's own error. **AGREES** d <= 2; **DISAGREES** d >= 3 and the error covers the
paper's stated systematics; otherwise **CAN'T TELL**. If the rival (fitted NFW or predicted halo) is also within 2, "agrees" is printed with
"so does the halo". A statistical error alone, a normalisation taken from another a0, or a simulation chosen to match, is CAN'T TELL.

## Rows
1. 2612.31334 (Monari, Milky Way): MCC1's labels, not redone.
2. 2611.02653 (Bai, NGC 5466 stream): V(50 kpc) = sqrt(G M / r) from M(<50) = 4.59 +0.48 -0.37 e11 against CFG553's sealed P5 V50; V_c(R0) 239.56 +1.46 -1.44.
3. 2612.00076 (Lee, 345 MaNGA spirals): Table 1's twelve bins of a_N/alpha. The paper fixes its velocity scale (0.6) with a0 = 1.63e-10, so only the SHAPE is
   comparable: one free factor C on alpha, chi2 on 11 degrees of freedom, for form B's law g^2/(a0+g) = g_N at both a0, against the paper's own sharp rule (Newton above
   a_dS, sqrt(a0 g_N) below) with the same free factor. Also the kernel 1/(1-exp(-sqrt y)). Second variant: the free factor on a_N instead (mass scale).
   Form B AGREES in shape if p >= 0.05, DISAGREES if p < 0.0027 in both variants. The best C is printed; no a0 is claimed.
4. 2608.08945 (Sosna, SPARC): replicate the sample (Q <= 3, 30 < i < 80, >= 5 points; report N against 126) and r = 0.464 in the low-acceleration half; then the same
   with form B's law in place of the empirical relation, both a0. Form B is a law of g_N alone, so any real extra dependence counts against it: DISAGREES needs p < 0.0027 for
   Pearson and Spearman AND the partial correlation at fixed baryonic mass, quality and inclination; otherwise CAN'T TELL (or AGREES if p > 0.05 in all).
5. 2608.19326 (Le, almost-dark Virgo galaxy, no velocities): a PREDICTION, isolated deep-limit sigma = (4 G M a0 / 81)^(1/4), an upper limit because Virgo's field lowers it.
6. 2612.30738 (Shamari): its isolated-MOND excess for five dark-matter-deficient galaxies and Abell 2029 beside the observed; words only.
7. Words only: 2610.33157, 2610.34437, 2609.00114, 2608.07112, 2610.18969, 2608.01632.

## Checks
Known answer A: the paper's own polynomial (its eq. 19) reproduces its Table 1 to 0.0005. Known answer B: a planted form B table returns C = 1 and chi2 = 0. Known answer C:
row 4 returns N within 5 % of 126 and r within 0.1 of 0.464; else row 4 is NOT EVALUABLE. Mutations: M1 the law replaced by Newton must fail row 3 (p < 1e-6);
M2 residuals shuffled between galaxies (seed 61206) must kill row 4's correlation (p > 0.05). Lean: the law's closed form solves g^2/(a0+g) = g_N; false twin fails.
