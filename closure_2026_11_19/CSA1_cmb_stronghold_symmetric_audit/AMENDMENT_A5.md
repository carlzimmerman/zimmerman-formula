# CSA1 amendment A5 (2026-11-19 21:06, post hoc, labelled as such)

Kappa = 1/2 FITTED; X = 5.41 FITTED; not theory closed.

- Seen: the graded fits L6P / B6P sit at tau 0.0966 / 0.0963 (the likelihood has no ell < 30 and no low-ell EE), 6.6
  sigma above Planck 2018 low-L EE (0.0532 +- 0.0066, the record's CO2 pin). Through the A_s e^{-2 tau} and
  theta-H0 directions that moves H0 (68.87 at L6P against 67.41 at the stalled stage-1 point, tau 0.070), and the
  BAO prediction score moved from 3.29 sigma (stage 1) to 0.47 sigma (L6P). So the out-of-sample BAO / H0 score is
  sensitive to the missing low-ell data.
- Added, post hoc and reported beside the graded numbers, never replacing them: L6T = L6 with a Gaussian tau prior
  0.0532 +- 0.0066 added to the objective (literature number, Planck's reionisation model; the same prior would apply
  to form B, whose linear era is identical), same optimiser and steps, start at L6P. Then its Hessian (prior included),
  the BAO / H0 prediction and the late-time stage carried on L6T (files with suffix _L6T).

## A5 addendum (21:13): the same tau prior on the footing-tied form B
- Seen: L6T PA 3737.230 (tau 0.0580, H0 68.28, X 5.293). Comparing it with F1A's / B5c's footing-tied fit (tau 0.070,
  no prior) would be asymmetric. So B5cT and B5aT (footing-tied form B, five free numbers, the same tau prior, same
  optimiser, start at F1A's best fit of that footing) are run too, after B5a.
