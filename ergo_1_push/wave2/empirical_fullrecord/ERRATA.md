# W2-C implementation errata (pre-outcome)

All items below were identified and committed before the graded `results.json` was
written.  No SPARC outcome was used to change a cut, parameter, model, prior,
threshold, or decision threshold.  The graded process loaded the corrected
fitting code; the verdict post-processing is separate and preserves both label
conventions.

1. **Optimizer fixed point.**  The first multistart winner could stop on relative
   function reduction while a nuisance direction was still moving, so the frozen
   tighter-rerun check correctly failed.  `fit` now follows tight L-BFGS-B reruns
   to a fixed point and applies the same `|Delta NLL| < 1e-8`,
   `max |Delta p| < 1e-6`, projected-gradient, and global-grid checks.  No model
   or tolerance was relaxed.
2. **Residual diagnostics.**  The acceleration trend used unscaled gas
   (`v2g` rather than `Upsilon_g v2g`); fixed.  The 2x2 weighted covariance now
   uses its explicit inverse with a pseudo-inverse fallback; this removes a
   numerical warning without changing the fit.
3. **Verdict sign erratum.**  The frozen prose defined
   `Delta AIC = AIC(eps0) - AIC(full)` but attached `FULL_PREFERRED` to the
   negative side, although AIC is lower-is-better.  Raw AIC values and deltas are
   unchanged.  `recompute_verdicts.py` preserves
   `verdicts_as_frozen_sign_labels`, writes the corrected labels, and evaluates
   the frozen fragility rule that the first implementation omitted.
4. **Likelihood AIC cross-check.**  The fit minimises
   `chi2_total + logdet(Sigma)`, while the frozen AIC omitted the log-determinant.
   The post-processing therefore adds `logdet_sigma`, `nll_total`, `aic_nll`,
   `bic_nll`, and NLL-based comparison labels.  These are additional diagnostics,
   not a replacement for the frozen numbers.
5. **Independent verifier.**  Before any real-data refit, the verifier was wired
   to `--run`, given an independent bisection implementation of the forbidden
   outer-only mutation, corrected to profile per-galaxy nuisances rather than
   evaluate them at zero, and vectorised over galaxies.  The synthetic end-to-end
   check reproduces `chi2_data` to `2.04e-5` relative and global parameters to
   `0.0030` dex.

The primary fit, the independent refit, and the verdict post-processing are
separate artefacts.  The two footings are never pooled.