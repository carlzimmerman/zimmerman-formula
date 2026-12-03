# G8b (H2) at the adopted P9, read by the frozen wording (FBR1 AMENDMENT A5)

**Word: STEP 1 MET AT P9, both footings.**
- Every gradient term keeps a positive coefficient, and the constraint stays strictly convex.
- **G8b stays NOT DECIDED.** Its second step, the Pi^6 blend's non-radial test, is still open.
- **The Jeans branch found in D2 is NOT COVERED BY H2's wording.** It goes to the owner as a question
  (`G8C_DECISION_MEMO.md`, second question).
- kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## The criterion, quoted

ARA3's G8: "health H1, H2, H3 | as ARA2 rows H1-H3" (ARA3 `FROZEN_CRITERIA.md` line 46). ARA2's H2
(`closure_2026_12_03/ARA2_bare_law_relativistic_action/FROZEN_CRITERIA.md` line 60):

> "No gradient instability | PASSES iff the operator of every new field's constraint or wave equation is elliptic / has
> positive gradient energy on Minkowski, FRW and the static MOND background (for the constraint: strict convexity, i.e.
> d(x mu)/dx > 0 for all x > 0)."

## Applied term by term

The quadratic action is V3X's, verified in `fbr1_h2_ladder.py` lines 168-173 (W4c-a2 PASS):

    L2 = -|grad dphi|^2/2K - dXi1 div dP - rho_tau |grad dsig|^2/2 - dP.H.dP/2 - (gamma_L/2) Theta (div dP)^2 + mu_K^2 dXi1^2/2K
    rho_tau = D.P - mu_K^2 Xi/K = D.P + rho_d

Where mu_K enters, and whether H2 covers it:
- **rho_tau, the gradient coefficient of dsig: COVERED.**
  - At P9 it is D.P + rho_d, and the dust density rho_d >= 0 (V3X `FROZEN_CRITERIA.md` line 80: "Dust rho_d = 0 (X3's
    knife edge, worst case; rho_d >= 0").
  - So at P9 it is at least V3X's worst case: minimum 3.98e-6 / 3.36e-6 a0 / (K r_M), positive (V3X README line 105).
  - The principal symbol "Omega^2 = gamma_L Theta (D.P + rho_d) |xi|^2" (V3X README line 29) stays positive, so the
    system stays hyperbolic.
  - FBR1 A1's finer ladder confirms the positive-definite gradient operator (min eig V-hat >= gamma_L, both footings;
    `fbr1_h2_ladder.out`).
- **The constraint's convexity: COVERED, and unaffected.** Form B's mu has d(x mu)/dx > 0 for every x > 0, and
  mu_K does not enter it.
- **The mass term + mu_K^2 dXi1^2 / 2K: NOT COVERED.**
  - It has no gradient, so it is not "gradient energy", and H2's wording does not grade it.
  - It produces D2's long-wavelength branch: omega^2 -> -rho_0 K for k below about mu_K. Every wavelength above about
    1,300 AU is unstable, with an e-fold of about 55 Myr.
  - This is the cold component's gravitational (Jeans) instability, the clustering P9 was adopted for.

## What follows

- Under H2 as written, P9 adds no gradient instability. G8b's first step is met at P9 on both footings.
- The row stays NOT DECIDED until the non-radial test of the Pi^6 blend is run.
- Whether a Jeans instability of the cold component inside the Solar System (stopped there only by rule 6) should
  count against "health" is not in the frozen criteria. That is the owner's question.
