# WBM10, second program: choices written down before any real speed was opened

Canonical and alt apart, never pooled. Information only. kappa = 1/2 and 5.41 are FITTED.

## Choices where the rules leave room

- r of a pair = ln(speed) - ln(middle speed of that pair in the 256 main Newton skies). Used for all sets.
- Balancing: entropy balancing (weights q exp(x lam)), own solver. Mix: 7 means, 7 mean squares, 6 colour tail shares (xb, xf: above 0.1, below -0.1, above 0.2). All and near: 7 means and the 6 shares.
- Middle and close pairs are joined with the inverse squares of their scatter over the 256 main Newton skies, for each contrast its own.
- Near and far: weights of the 3-nearest balanced reading (1 / (error^2 + systematic^2), systematic = registered error times law's effect / (gamma - 1)). Law's effect D = law skies minus Newton skies of that reading.
- Error = largest of: main skies, 64 known skies, 300 resamplings (one exponential weight for each pair, the same in all sets of a pool; no new balancing). For T - I the same three are taken of the difference itself.
- Shares = minus contrast / D.
- Joined reading: pools averaged with 1 / error^2, zone by zone; weak pairs unweighted.
- Before the real speeds are opened, sky 0 of the known ones stands in for them in the resampling.

## The other way: a smoother that learns from middle and close pairs only

1. Each speed is turned into u = the share of the pair's own 256 Newton skies that are slower (0 to 1, middle 0.5). u is bounded, so a few fast pairs cannot pull it, and it is linear in what follows.
2. Learner: kernel ridge regression (Gaussian kernel, the units of WBM5's matching, 1,200 fixed centres drawn from the training pairs) of u on the seven properties, with a free level for the middle and for the close pairs. Near and far apart, each footing its own.
   Width from (2, 4, 8, 16) units and stiffness from 9 steps of ten, chosen by 5-fold cross-validation of squared error inside the training pairs. Every sky is tuned again by itself.
3. Prediction for the strong pairs = mean of the learnt function under the "near" weights minus its plain mean over all strong pairs. Turned to ln speed with the slope d(mean u)/d(ln speed), found by shifting the skies by +-0.05.
   Beside it the measured contrast in u, done the same way, and the measured contrast of middles.
4. Errors: the same on the 256 main and the 64 known skies, the larger one. Main skies stand among the 256 that define u; the known ones do not.
5. A ridge smoother shrinks weak signals towards zero. So the share it gives back is measured: a slowness gathered round the weak pairs' own kind (1.5 spreads wide), made as large as the gap between the two readings (0.4 of the boost in the strong pairs), is put on the known skies and predicted. Both the plain prediction and the one divided by the share given back are quoted.
6. Shown beside it, no vote: 3, 30 and 300 nearest training pairs averaged (no tuning, less shrinking).

Reading: the prediction agrees with KIND if it is 2 errors from 0 with the sign of the measured contrast and within 2 of it.

Added after the run on made-up skies, before any real speed was opened: where nothing is there the cross-validation mostly picks a flat surface, so the scatter of empty skies (0.007 of the boost) is far too small an error once something is there. The error is therefore the largest of main skies, known skies and the skies with the planted slowness.
