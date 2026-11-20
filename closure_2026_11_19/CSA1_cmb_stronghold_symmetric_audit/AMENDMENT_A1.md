# CSA1 amendment A1 (2026-11-19, after KA1, before any graded fit number)

Kappa = 1/2 FITTED; X = 5.41 FITTED; not theory closed.

- KA1 as first coded profiled the nuisances from f1a.py's default start (X0) and read PA 3742.1355 at F1A's canonical
  best fit, 1.978 above F1A's 3740.1571 (frozen tolerance 0.05): FAIL as coded.
- Diagnosis (ka_A1_check.out): with F1A's own theory function the same cold nuisance start gives 3742.1344; with the
  nuisances warm-started from F1A's recorded best-fit nuisances it gives 3740.15711 for F1A's theory and for mine
  (max |D_TT difference| = 0.0). So the theory call is identical; the 1.98 is a local minimum of the nuisance profile
  (the 9 CamSpec nuisances, several at bounds), which F1A's fits avoided by warm-starting.
- Change: KA1 is read with the warm nuisance start (as every CSA1 fit, the Hessian and E1 already do). KA1 then
  passes (difference 7e-9). Consequence stated, not hidden: the profiled chi2 carries a start dependence of order 2
  in this likelihood; both sides use the same warm start, and the null arm N1 tests the fit-level reproducibility.
