# R6 — the two weighting/estimator puzzles left by R5

Lane `deepseek_push/AGENTS_2026_12_19_R6_WEIGHTING`; `r6_weighting.py`, `r6_weighting.json`.
Information only; no gate word; footings never pooled. Same estimators as R3/R4/R5/REDTEAM:
form-B inversion a0_eff/a0 = y x (x−1) on the record rows (outermost point), and the same
inversion at every rotmod point for the per-galaxy medians and SB slopes (Ud 0.5, Ub 0.7).

## (A) D1b — the within-galaxy SB slope depends on the weighting

Per-galaxy OLS slope of log10 a0_eff on log10(SBdisk+SBbul) over the SB>0 points, `n_gal` 151,
2700 points (the CL3A sample):

| estimator | value |
|---|---|
| pooled fixed-effect (variance-weighted; CL3) | **−0.0082** |
| per-galaxy unweighted mean | **−0.1011 ± 0.0299** |
| median per-galaxy slope | −0.0611 |
| sign test (fraction negative) | 58.3 %, p 0.050 |
| n-weighted mean | −0.0525 |
| inverse-variance weighted (IVW) mean | +0.0383 (nominal se 0.0025) |
| random-effects (DerSimonian–Laird, τ² 0.0229) | **−0.0527 ± 0.0141** |
| heterogeneity Q (df 150) | 3424 |
| SD of per-galaxy slopes / median per-galaxy se | 0.368 / 0.067 |

The estimators disagree by construction: pooled FE weights by within-galaxy SB variance and
n (big spirals dominate); the unweighted mean weights every galaxy equally (dwarfs count);
IVW over-weights the smallest-se slopes (Q 3424 says the SEs are not a valid inverse-variance
scheme). The random-effects mean (which allows the heterogeneity) is −0.053 ± 0.014 — a
3.7σ negative slope, opposite in sign to a local-density enhancement. **D1's "exactly zero"
is withdrawn; the correct statement is "estimator-dependent: −0.008 (pooled) to −0.10
(unweighted); RE −0.053 ± 0.014; sign opposite to a density response."**

## (B) SBeff vs morphology — the joint-fit answer depends on the estimator

n 153; corr(T, log SBeff) = −0.852.

| estimator | predictor alone | joint SBeff | joint T |
|---|---|---|---|
| record (outermost point) | SBeff +0.1312 ± 0.0345 (r² 0.087); T −0.0318 ± 0.0093 (r² 0.072) | +0.1077 ± 0.0661 | −0.0074 ± 0.0176 |
| median over radii (la_med) | SBeff +0.1007 ± 0.0402 (r² 0.040); T −0.0288 ± 0.0106 (r² 0.046) | +0.0313 ± 0.0767 | −0.0217 ± 0.0204 |

(In R5's memo on la_med with CamB excluded the joint SBeff is +0.009 ± 0.074; CamB accounts
for the difference to +0.031 here.) On the record estimator SBeff retains the larger joint
coefficient; on la_med T does. The two are nearly collinear (r −0.85) — the data cannot
separate them on either estimator, and the choice of a0_eff summary flips the answer within
the errors.

## Reading

Neither puzzle is a law yet. (A) makes D1's closure statistic-dependent (the honest wording
in the door ledger's D1b stands). (B) confirms R5's demotion: the "SBeff anomaly" is a
variation along the surface-brightness/morphology axis, not separable from T, and (per
REDTEAM/R5) not invariant to the baryonic normalisation (Ud, Ub) or to the empirical stellar
M/L. What would settle both: a per-galaxy mass model fixed from stellar-population synthesis
(no fitted M/L), and a sample with the same T span as SPARC to break the collinearity.
