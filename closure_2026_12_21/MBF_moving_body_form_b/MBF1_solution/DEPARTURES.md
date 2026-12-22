# MBF1 departures from CANDIDATES.md and from the frozen file

1. **The steady potential-flow term was not added to f.** CANDIDATES listed the term 2 (w/v_c)^2 (r/R_h)^2 (X15 S3's
   p = 2 branch). The analysis showed that a smooth steady single-stream inflow exists only for w below c_s at the halo
   edge, which is 4-14 km/s. At the graded speeds the ambient stream folds at the edge instead, so the term is reported
   as information and f carries the swept-charge bound in its place. This is found against the CANDIDATES expectation;
   it is not a choice made to improve a number.
2. **Static reference with an external field.** It uses TP01's aligned scalar ansatz, read spherically
   (phantom = d[r^2 (g - g_N)]/dr / (4 pi G r^2)), not an AQUAL solve. The isolated (e = 0) rows are exact law S.
3. **The Sun's ambient charge** is a flat-curve spherical estimate of the Galactic phantom at R0 (233 km/s, 8.2 kpc),
   good to a factor of about 2. The Sun is not in the TSV (galaxies only, as the task specifies).
4. **Unheld start at w = 0** is written NA in the TSV. An infall-budget estimate was added
   (`mbf1_estimates.out`, "Unheld start at w = 0"), which CANDIDATES did not list.
5. **Added beyond CANDIDATES** (all information):
   - hosted constant-velocity cases (satellites, a dwarf, globulars, cluster members);
   - the T3 drag radius r_t = sqrt(GM/g_ext);
   - the cluster's own carried halo (1e14);
   - the cosmic-background threshold (case ii, 0.65 / 0.69 m/s).
6. **TSV coverage.** The TSV has the isolated rows (e = 0) only, with dir = avg. The e = 0.01 rows and all eleven speeds
   are in `mbf1_estimates.json`. Along / across is given only for the linear thresholds (case iii), not for f.
7. **No time-dependent evolution.** Section 3's "until a steady state is reached or 10 Gyr" is the numerics lanes' task.
   Here, the time to steady state is analytic: the interior is steady at once (C4), the linear relaxation time is r/c_s,
   and fold times are cited from X10. They are not computed.
8. **C2** reproduces SHO30's moving-source formula from its two linear equations (copied into `mbf1_equations.py`), not
   from its full action.
9. **mu_K = 1e9 per Mpc** reads NOT EVALUABLE, because line 47 is not law S at the graded radii. CANDIDATES expected
   this as a possibility.
10. **G13a's card word changed after the frozen file was written.** Carl's decision of 2026-12-21 (commit 3119a0be6b)
    reads G13a NOT DECIDED, where the frozen file has PASSES, FRAGILE. The rows table notes both.
11. **Record readings corrected** (section B, C3):
    - X15's "a moving source does not carry its hedgehog" is a statement at O(M) about a clock at rest that holds no
      charge. V3_FULL_PICTURE line 279's consequence for the Sun is too strong.
    - H5 / O1's r_cap applies only to an unheld body, and marks focusing, not capture.
    - HSX2's "any lambda = 0 theory, form B included, loses the extra pull for any moving source" holds in its quadratic
      model, not for form B's carried halo.
12. **A line added to `mbf1_estimates.py` after the c1ecc6d227 commit** (the case-ii threshold printout). Both runs were
    redone and the outputs re-committed with RESULT. No earlier number changed.
