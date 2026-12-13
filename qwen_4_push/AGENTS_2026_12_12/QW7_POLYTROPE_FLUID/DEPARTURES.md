# QW7_POLYTROPE_FLUID: departures from FROZEN_CRITERIA.md

- **D1. KP1's line was mis-set.**
  - **What went wrong.** KP1 asked that n = 30 match the isothermal solver to 5 % on an X-COP cluster at the
    QW7_HYDROSTATIC_FLUID fit. At that fit the depth x = dPhi/c^2 reaches about 20. There (1 + x/30)^30 and e^x
    differ by tens of percent: the gap goes as x^2/(2n), and the measured maximum is 0.71. So the known answer
    itself was wrong, not the solver.
  - **What is reported.** The frozen KP1 is reported as FAIL. Next to it is the convergence check it was meant to
    be: n = 1000 against exp at <= 5 % (`KP1_n1000_vs_exp`).
  - **Effect on the word.** The word does not rest on KP1.
- **D2. KP2 fix.** A TypeError (`math.log` applied to an array) in KP2's closed form was fixed before any graded
  number. The closed form is unchanged.
