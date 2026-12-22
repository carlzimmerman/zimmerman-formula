# I1, first run on the locked group (written 2026-12-22 02:51, before opening the first run's answer or scripts)

598 galaxies, 4260 radii seen on both sides, a0 free. Own code: `i1_prep.py`, `i1_fit.py`, `i1_locked.py`; output `I1_locked.out`.

| size | value | error from the fit's curvature | a0 (1e-10 m/s^2) | -2 ln L gained over size 0 | lost if held at 1 |
|---|---|---|---|---|---|
| A, the action's own disc field | -0.37 | 0.22 | 1.15 | 3.1 | 43.0 |
| B, the settling rule | +0.28 | 0.31 | 1.23 | 0.9 | 5.8 |

Simulated speeds with known size (25 copies each, `I1_mocks.txt`): A returns -0.04 for 0 and 0.96 for 1 (spread 0.29, 0.28); B returns -0.05 and 0.94 (spread 0.30, 0.29). So the honest error is nearer 0.29 for A and 0.30 for B.
With the frozen model errors added in square (0.23, 0.38): A = -0.37 +- 0.37, B = +0.28 +- 0.48. By the frozen words: A LIKE THE ROUND RELATION, B NOT DECIDED.
Information only; no gate word moves; a0's kappa = 1/2 and the rule's 0.02 are FITTED.

Added minutes later, same run: errors by resampling galaxies (60 full refits each): **A = -0.37 +- 0.31, B = +0.28 +- 0.40**. With the model errors: +- 0.38 and +- 0.55. The words stay the same.
