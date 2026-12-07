# D0PN1 departure D1 (POST RESULT, committed alone before its script is run)

Seen in the main run (bfd2c9b13a): at c2 = 0 the linear system has a unique solution, so the frozen H1 word
prints "UNIQUE IN THE METRIC (alpha_2 = 0)", with G_N / G = 1 and alpha_1 = 0, i.e. the GR values, whereas for
every c2 > 0 G_N / G = 2(K_B - lam - 2)/(lam (K_B - 2)) and alpha_2 diverges as 1/c2. The solve shows why: at
c2 = 0 the aether equation for dA^z carries an overall factor v_z, and dA^z enters it only multiplied by v_z,
so the solution has dA^z of order 1/v_z.

The frozen words did not foresee a unique solution whose aether amplitude is not small. This departure adds,
as a description and not a new word: (i) the leading power of v_z in dA^z at c2 = 0 and at c2 > 0; (ii) the
static-source (v = 0) G_N / G at c2 = 0, against the moving-source value as v -> 0; (iii) if (i) is negative
and (ii) differs, the description "NO SLOW-MOTION LIMIT AT c2 = 0: the aether perturbation is O(1/v) and the
metric jumps between a static source and any moving one; the PPN expansion does not exist there". The H1 word
stays printed as frozen. Script: d0pn1_d1.py (imports d0pn1.py unchanged).
