# SEF1 RESULT: a floor for the filtered khronon that keeps SFA1's static law exact

Criteria 67f4eb12ed; departures 0dea576d1b (D1 stage B's member, D2 powers n >= 1, D3 mutant). Both were committed alone,
before the numbers they govern. Information only: adopts nothing and changes no gate word (G8 stays as recorded).
kappa = 1/2, 5.41 and ell FITTED. Footings never pooled. Not blind. No fetch; JPK1's fetched formulas are used.

## Words

| stage | canonical | alt |
|---|---|---|
| A, frozen static model | **A STATIC-EXACT FLOOR EXISTS** (n = 0 only; n = 1, 2: none) | same (stage A is footing-free) |
| B/C on that member | **A JOINT WINDOW EXISTS**: 660 of 2,300 cells | **A JOINT WINDOW EXISTS**: 660 of 2,300 cells |

**The stage A word is WITHDRAWN as a statement about the theory (post hoc, below).** The exactness holds only in the
frozen static model. That model gives the chi equation's residual E the phantom's secant coefficient m both in its
value and in its variation. The nonlinear phantom varies with its tangent coefficient w, which is not m. This is the
same class of mistake as FSY1's linear-m split. The criteria should have kept the two apart, and they did not.

## Stage A (sympy, `sef1.py`)

- **Controls:** KS1 (SFR1), KS2 (JPK1's P^2 member: A1 and A3 exactly) and KS3 (E^2 keeps the law exactly; its
  floor at F = 0 is 0) all pass. KS4: the symbolic K_kin of the general 12-coefficient form matches a numerical
  elimination on 200 random draws, max relative error 1.8e-13.
- **(P - c chi)^2:** bends the law for every c, as guessed.
- **n = 0, the F = 0 slice:** two branches keep the law up to a constant.
  - The first is degenerate (s0 = 0, K0 = -1).
  - The second is the tuned branch: u_CC = 0, u_CE = (u_PC u_PE + u_PP) / (u_PE + 2 u_PP), u_EE = u_PE^2 / u_PP.
    With v = 0 it keeps the full static law, for all m and F, as Phi = (1 + K0) phi_N (1 + F m F). Its kinetic symbol
    is exactly K_kin / k^2 = K0 + (1 + K0) w F^2: SFR1's symbol plus a constant floor, with
    K0 = (2 u_PC - r) / (1 - 2 u_PC) and r = u_PP^2 / (u_PE + u_PP)^2.
- **A concrete member passes (S), (K) and (H):** u_PP 1e-12, u_PC 1e-6, u_PE 9.99e-10, u_CE 1.0e-3, u_EE 1.0e-6.
  It gives K0 = 1.0e-6, K > 0 on F in [0, 1] at both footings' w, and a static ratio of 999999/999998 = 1 + K0.
- **Its simplest limit** (u_PP, u_PE -> 0) is q = 2u chi (P + E): an A . D chi cross term, paired with
  D chi . (the chi equation's residual).
- **n = 1, 2 (D2):** the only branch identical in the k-dependent scale has every floor coefficient zero. There, K0 = 0
  and no floor exists.
- **Run record:** the first complete run (`run_sef1_bugged_selection.txt`) built the concrete member on the degenerate
  branch by a selection bug and printed the opposite stage A word. The selection was fixed (the branch whose s0
  depends on u_PP) and the run repeated. Both runs are committed.

## Stage B/C on the member (D1: one parameter, kappa = K0 / (1 + K0), alpha = 2 kappa, S1 strict)

Both footings give the same numbers, the same window as JPK1's post hoc reading, now with S1 holding in the frozen
model:
- **H1:** passes in 2,286 of 2,300 cells. kappa_H at lambda_s = 0 is 1.78e-9.
- **Stage B:** 1,530 cells. **Every row:** 660 cells, with kappa from 1e-12 to 1e-5 and lambda_s from 1e-12 to
  1.8e-4.
- **With the pulsar alpha_2 line:** 424 cells. **With Cherenkov:** 508 cells, kappa up to 5.6e-7.
- **sup c_chi / c** over the window: 0.1 to 3.5e4. **Lambda_p:** 3e10 to 1.1e16 GeV, reported.

## Post hoc: secant and tangent kept apart (`sef1_posthoc.py`, labelled; no word)

The static field equations are rebuilt with E's value at secant m and its chi-variation at tangent w.
- **Control:** with w = m this reproduces stage A's exact law.
- **With w != m:** the tuned branch's law depends on m and w again.
- **For the simplest member, q = 2u chi (P + E) with kappa = 2u:**

      Phi / (phi_N (1 + F m F)) = (1 - 2u - F^2 (u w + (u - 1) m)) / ((1 - 2u)^2 (1 + m F^2))

  - Its non-constant part is u (m - w) F^2 / ((1 - 2u)(1 + m F^2)), which at first order is
    (kappa/2)(m - w) F^2 / (1 + m F^2).
  - By hand, with the radial tangent w = d(y nu)/dy - 1 (an estimate; the real w carries direction-dependent
    parts): (m - w) / (1 + m) is 0.28 at y = 1, 0.48 at y = 1e-2 and 0.50 at y = 1e-4. So the bend is at most about
    kappa/4. That is at most 2.5e-6 at the window's top (kappa = 1e-5), and it does not grow in the deep MOND regime.
  - JPK1's P^2 member bends by delta_alpha m F^2, which grows as m does: about 1e-3 at y = 1e-4 for the same top.
- **What the post hoc reading says.** No member found here is exact once secant and tangent are apart. The tuned
  branch bends the law by an amount bounded at about kappa/4, roughly 400 times smaller than JPK1's at y = 1e-4.
- **Not computed:** whether any member of the full family, including the filtered v parts, is exact with w != m.
  That needs stage A redone with the split.

## Controls, MUTATE, Lean

- **MUTATE** ((S) dropped; `sef1_MUTATE.*`): JPK1's P^2 member passes (K) and (H), so the mutant reads A STATIC-EXACT
  FLOOR EXISTS. As D3 says, this shows only that the search can return a yes. It does not discriminate here.
- **Lean:** `SEF1.lean` exits 0 and `SEF1_MUTATE.lean` exits 1. The certificate re-derives the stage A word from the
  flags (n0 1, n1 0, n2 0) and each footing's stage B/C word from 660 cells.

## Limits

- **Linear phantom in the frozen static model.** The secant and tangent split above is the main one.
- **Frozen-Fourier WKB on SFR1's band**, as in JPK1.
- **Background linear terms:** the A . D chi cross term carries a matter coupling of the clock, about u 4 pi G rho.
  It is not modelled, and it is below 1e-30 s^-2 in the local ISM against |rho~| of 2.6e-28.
- **Stage C maps the member to the khronometric alpha through its F = 0 form**, which is exactly JPK1's
  delta_alpha form with kappa = K0 / (1 + K0). The checks run in the scalar sector only.
- **No nonlinear action is built.**
