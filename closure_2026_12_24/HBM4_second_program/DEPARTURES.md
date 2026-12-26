# HBM4 second program: failed or changed steps

1. **Line integral, before any planted sky or real line.** On a made-up spectrum the first version gave empty values (5
   of 19,932 table cells), all for Vrot sin i near 250 km/s, where the line's horns cross the window's edge. Repaired
   with finer steps in the centre (every 5 km/s instead of 20) for Vrot sin i of 190 km/s and more. Both versions agree
   elsewhere to 0.0001 in ln L.
2. **First test of the galaxy likelihood** was off by up to 0.4 in ln L for the brightest lines. The cause was the test,
   not the program: it read the table with straight lines between nodes. With the program's own smooth reading the two
   agree within 0.03 (`out_test_model.txt`).
3. **Joint real fits run anew with a longer sampler.** In the first full run two of the 59 fits missed the plan's
   convergence line (split R-hat of D below 1.03): canonical main row A + C (1.030) and its fine version (1.049). A and C
   prefer different values of f, gg and e, so the joint chains move slowly between regions. `PLAN.md` asks for a longer run
   in that case. **All** joint fits of both footings were run anew, not only the two: four chains in place of two, three
   times as many cheap steps, half of the proposals taken from a store of burn-in points, at least 800 independent draws
   and R-hat below 1.015 asked for. This was decided after the first numbers had been seen; it changes no rule of the
   model, no table and no score. The first numbers are kept in `out_real_first.txt` and `out_real_first.json`. Fits of A
   alone and C alone were not touched, nor were the planted skies.
   Outcome of the rerun: all 23 joint fits meet the longer sampler's own line (R-hat of D at most 1.014, at least 900
   independent draws). No word and no row changed. Joint middles moved by up to about 0.03 between the two runs (main row:
   canonical 0.005, alt 0.018), more than the counted draws suggest for some rows; so the sampler's own noise in a joint
   middle is about 0.02, well below the errors quoted, but not below the margin of the canonical row f = 1.
