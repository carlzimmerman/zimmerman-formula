# HHG1 departures

## D1 (POST RESULT: run 1 was read; committed alone before the fix and the rerun)

Run 1 (`hhg1.py` as first written; its log is kept as `run1.log`) failed K1 on both footings and nothing else. The
first half of K1 passed: the HiGHS LP maximum of Q(r_t) equals the best two-planet bound to 4.4e-16 / 6.7e-16. The
second half (the bound is attained by a feasible step profile) read False because of a defect in the check, not in the
LP: at the first sampled r_t, which is Saturn's radius itself (rho = 0), the Earth-Saturn and Mars-Saturn bounds tie
(both equal e_S), the code took the first pair (Earth-Saturn), and that pair's step profile violates Mars's lower row
(Q_M = -7.2e-5 against -e_M = -3.5e-5). The Mars-Saturn step profile at the same r_t is feasible on all six planet rows
(checked by hand in exact rationals: Q_E -5.45e-5, Q_M -e_M, Q_S +e_S). Every other sampled r_t uses Mars-Saturn.

Fix (no number changes): the attainment test tries every pair that attains the minimum and passes if one of them gives
a feasible step profile.

Also in D1, with no number changes:
- The Lean generator writes `set_option maxRecDepth 200000` at the top of `HHG1.lean` and `HHG1_MUTATE.lean`. Run 1's
  generated file stopped on Lean's default recursion depth in the long certificate lists (`decide` over `List.all`);
  with the option the same file checks, exit 0 (tried on a scratch copy, nothing committed from it).
- K2 prints the radius at which each shot solution ends (the bisection keeps the undershoot side, which stops where
  sigma reaches 0), because run 1 printed "nan" for where the member meets the law. Print only.

Run 1's words, read before this departure: A-word CHEAPEST FLIP CLOSED (both footings); R1 SCREENED IN PART
(R*_A 27.49 / 28.59 kAU); lane words NOT EVALUABLE. The rerun must reproduce every run-1 number outside K1.
