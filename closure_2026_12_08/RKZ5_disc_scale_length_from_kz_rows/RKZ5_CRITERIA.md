# RKZ5 FROZEN CRITERIA: the disc scale length each reading needs to fit the vertical-force rows

Written 2026-12-08 at about 00:25 UTC (clock read first) and committed alone, before any code or table of this lane
exists. Opened under the owner's "keep all lanes cranking" and "we gotta figure this out bro.." (about 00:05 UTC), as
the follow-on RKZ4 named. kappa = 1/2 FITTED. Canonical / alt, never pooled. Form B, rule 6 and P9 stay adopted.
**Changes no gate word.** Adopts nothing. A halo is a comparison model only.

## 1. Question

RKZ4: no model gives the slope of the 43 rows of K_z(R, 1.1 kpc), 2.69 +- 0.14 kpc; even on the corner whose stellar
disc is a single exponential at the star-count value 2.64 kpc the models give 3.3 to 4.0. Amplitude favoured the
disc-hugging reading, slope favoured none. One number is left free here, the stellar disc's scale length R_d, with the
local stellar column held at its settled value.

1. Which R_d does each reading need, and does it fit the rows there?
2. Is that R_d inside the star-count measurement (2.64 +- 0.13 kpc)?
3. At their own best R_d, do the rows separate the disc-hugging reading from the round ones?

## 2. Inputs

- **Census family:** MWH1's shape E as it stands (`closure_2026_12_07/MWH1_halo_free_mw_census/run/mwh1_shapes.py`,
  `make_comp("E", Sigma0, Mb, Rd)`): single exponential stellar disc, Lian's vertical profile, local stellar column
  Sigma0 = 33.0628551 Msun/pc^2 at R0 = 8.122 kpc, McMillan's gas, amplitude and normalisation as RKZ3 built corner
  H3. R_d on the grid 1.6, 1.8, 2.0, 2.2, 2.4, 2.64, 2.9, 3.2 kpc. Two bulges, never pooled: **V** = Valenti's mass
  (corner H3's) and **Li** = Lian's (corner H1's). Sixteen census variants.
- **Fields:** Newton and the exact field (both footings) through PSR1's solver exactly as RKZ3 built them (same grid,
  same extent). RM-v and RM-phi by RKZ3's constructions (`rkz3.py`), unchanged.
- **The predicted halo:** built only if LFL1's contracted halo can be formed from each variant's own baryon profile
  by the route PSR1 and RKZ3 used, and that route reproduces RKZ3's stored H tables on corner H3 at s = 1 within 0.5 %
  in K_z(R, 1.1) over R 4.5 to 9 kpc. Otherwise the halo is omitted and that is stated.
- **Data:** RKZ4's (the 43 rows, frame, error sets E1 and E2), through `rkz4.py`'s loader, unchanged.
- **Star counts:** R_d = 2.64 +- 0.13 kpc (Licquia & Newman 2016, as the record carries it:
  `rebuild_2026_10_22/DA1_definition_audit/da1_d4_d5.py`, and MWH1's own shape E). Printed beside it, information:
  the review value 2.6 +- 0.5, and 2.15 +- 0.14, the dynamical value of the rows' own source.

Known to the author: RKZ4's numbers at R_d = 2.64 with bulge V (corner H3). Not known: any number at another R_d.

## 3. Statistics and words (per footing, bulge and error set)

chi2_X(R_d) = RKZ4's chi-squared of reading X on the variant, at each grid value. chi2min_X = the smallest on the grid.
R_d,X and its error: the parabola through the lowest grid point and its two neighbours (minimum, and where it rises by
1; the error is multiplied by sqrt(chi2min/(N - 1)) when that exceeds 1). If the lowest point is the first or last of
the grid, R_d,X reads **AT THE EDGE** and V2 is not given for it.

- **V1, fit:** X **FITS** if chi2min_X has p >= 0.0027 at N - 1 degrees of freedom; else **DOES NOT FIT**.
- **V2, star counts:** z = (R_d,X - 2.64)/sqrt(error^2 + 0.13^2). **CONSISTENT** if |z| <= 2; **INCONSISTENT** if
  |z| >= 3; else **MARGINAL**.
- **V3, geometry:** **DISC-HUGGING SEPARATED** if chi2min of the exact field is lower than that of RM-v and of RM-phi
  by 9 or more each; **ROUND SEPARATED** if the lower of RM-v and RM-phi is lower than the exact field's by 9 or more;
  else **NOT SEPARATED**. A word that differs between the two bulges carries "(bulge dependent)"; between E1 and E2,
  **DEPENDS ON THE ERROR ADOPTED**.
- **Information, no word:** the same for Newton on the baryons and for the halo if built; the circular speed at R0 of
  each variant under the law in the plane, the exact field and Newton; the stellar mass of each variant.

The lane's first line is V3 with V1 and V2 for the three readings, at E1, per footing.

## 4. Controls (all must pass before stage 2; else NOT READY and no word)

- **C1:** the family at R_d = 2.64 with bulge V reproduces RKZ3's stored tables for H3 at s = 1 (Newton and both exact
  fields) to 1e-6 relative in g_z at R0, z = 0.2, 0.5, 1.0, 1.1.
- **C2:** the stellar column at R0 over all z is 33.06 within 1 % on all sixteen variants.
- **C3:** PSR1's flux and circulation check on every exact-field table, within 1 %.
- **C4:** RKZ4's chi-squared values for H3 at s = 1 (RM-v, RM-phi, exact field, Newton; both footings, both error
  sets) are reproduced from the new tables at R_d = 2.64, bulge V, to 1e-6 relative.
- **MUTATE:** the rows' radii assigned in reversed order (RKZ4's mutant). The data-path control must fail.

## 5. Order

Criteria (this file) alone. Then the table build (blind: the builder computes no K_z at 1.1 kpc beyond the points C1
names, and no chi-squared). Then the grader and stage 1 (controls) committed. Then stage 2 once. Then a Lean
certificate with a planted-false twin, RESULT.md, push.

## 6. By-hand expectation (may be wrong)

A shorter disc steepens K_z(R) and, at a fixed local column, raises it at the inner radii. Guess: Newton's slope
matches the rows near R_d = 2.1; the exact field needs a shorter disc than the round readings to match the slope
(about 1.8 to 2.0) but less extra amplitude; the round readings sit near 2.0 to 2.2 if they fit at all. Every reading
lands below the star-count value by 2 to 4 errors, near the rows' own dynamical 2.15. V3 is likely NOT SEPARATED.

## 7. Limits stated before the result

- The rows are equilibrium dynamical estimates from one source with formal errors (RKZ4's limits). The source's own
  dynamical scale length is 2.15 +- 0.14 kpc, so agreement with that number tests nothing.
- A single exponential with one scale length for all stars, with the local column fixed, is a one-parameter family
  chosen by hand; the real disc need not lie on it. The gas is held at McMillan's.
- A short disc at a fixed local column is a heavy disc; the circular speed is printed so that a fit bought with an
  impossible rotation speed is visible. It is information here, not a word.
- The three readings are shapes chosen by hand, not derived from the action at P9.
- Not blind in the strict sense: the rows and RKZ4's result were known before the lane opened.
