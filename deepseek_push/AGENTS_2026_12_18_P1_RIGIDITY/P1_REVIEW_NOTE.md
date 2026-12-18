# P1 review note (2026-12-18)

Independent check of `P1_rigidity_memo.md` before push. Information only; adopts nothing; no gate word
moves; frozen v3s kappa = 1/2 FITTED; footings never pooled. The P1 memo itself is not edited.

## Reproduced

- `p1_rigidity.py` re-run for all three noise models: the three JSON outputs are byte-identical to the
  committed ones (beta +0.1131 independent, +0.1143 correlated, +0.0526 floor).
- The script had an absolute home path for the SPARC folder; it now finds the repository root with
  `git rev-parse --show-toplevel`. Outputs unchanged.

## Red team: fixed M/L is not the same as no M/L trend

P1 fixes the stellar M/L at 0.5 / 0.7 for every galaxy. That removes the *fit freedom*, but it does not
test whether the *true* M/L varies with surface brightness (low-SB discs are bluer, and plausibly have
lower M/L). If they do, a single fixed value over-counts baryons in low-SB galaxies, lowering their
implied a0 and producing a positive SBeff slope by itself.

`p1_ml_trend.py` re-runs P1 unchanged except that the stellar M/L of each galaxy is multiplied by
(SBeff / median)^gamma (`p1_ml_trend.out`, `p1_ml_trend.json`; gamma = 0 reproduces P1 exactly). Over
the sample's 5-95 % SBeff range (2.3 dex) gamma = 0.05 / 0.1 / 0.2 means an M/L change of
0.12 / 0.23 / 0.46 dex.

| gamma | independent beta (z) | correlated beta (z) | floor beta (z) |
|---|---|---|---|
| 0 (P1) | +0.113 (2.8) | +0.114 (3.4) | +0.053 (1.3) |
| 0.05 | +0.102 (2.5) | +0.097 (2.8) | +0.007 (0.2) |
| 0.10 | +0.094 (2.2) | +0.069 (1.9) | +0.000 (0.0) |
| 0.15 | +0.091 (2.0) | +0.064 (1.7) | -0.003 (-0.1) |
| 0.20 | +0.103 (2.2) | +0.036 (0.9) | -0.045 (-0.8) |

## Reading

- A modest true M/L trend (0.1-0.2 dex across the sample) cuts the correlated slope from 0.114 to
  0.07-0.10 (below CL4's 0.10-dex line at gamma 0.1) and removes the floor-model slope entirely. The
  independent-noise slope barely moves.
- So P1 rules out the fitted-M/L / distance *freedom* as the cause, but not a real M/L-SB trend. The memo's
  "not an estimator artefact ... the anomaly's carrier must be real" is stronger than the data allow; the
  defensible statement is: the slope survives fixed catalogue M/L and distance, and it shrinks by up to
  ~40 % (correlated) under a 0.2-dex M/L trend.
- A deciding test needs an external per-galaxy M/L (e.g. colour-based) rather than a fixed value or an
  assumed power law.

## Caveats

- The power law in SBeff is an assumed form, not a stellar-population model; gamma is scanned, not fitted.
- The hierarchical sample changes slightly with gamma (the s0 cut), as it does between noise models in P1.
