# FROZEN CRITERIA — K13: the counterterm budget for restoring κ = 1/2 from the full J_x tail

Lane `deepseek_push/another_kappa_attempt`. Written 2026-12-17 before the formal K13 script,
note or committed numbers. **Disclosure:** exploratory scipy root scans of the positive
counterterms were run in the terminal before this charter; brackets and criteria are fixed now.
K13 is a quantitative follow-up to K9's statement that a UV completion keeping κ = 1/2 must
cancel the cubic/quartic tail; no new parameter enters the frozen record; no gate word moves.

## Setup

K9's exact normalizable potential is
$$V_{\rm ex}(y)=3[y-\ln(1+y)]=\sum_{p\ge2}\frac{3(-1)^p}{p}y^p
=\frac32y^2-y^3+\frac34y^4-\frac35y^5+\frac12y^6-\cdots$$
with Taylor coefficients $c_p=3(-1)^p/p$. Consider adding a single positive counterterm of
degree $p\in\{3,4,5,6\}$:
$$V_{p,\delta}(y)=V_{\rm ex}(y)+\delta\,y^p,\qquad \delta>0.$$
At large $y$, $V_{\rm ex}\sim3y$ but $\delta y^p$ ($p\ge3$) dominates positively, suppressing
the heavy tail and lowering κ from 0.5147325 toward 1/2. For $\delta<0$ the potential tends to
$-\infty$ and the partition integral diverges.

Also test the quadratic counterterm $\delta y^2$ ($\delta>0$), which keeps a Gaussian-like
quadratic leading term.

## Criteria (PASS/FAIL fixed before formal script)

| id | criterion | PASS condition |
|---|---|---|
| U0 | Taylor audit | sympy coefficients $c_2..c_6 = 3/2,-1,3/4,-3/5,1/2$; $V_{\rm ex}-\sum_{p=2}^{6}c_py^p=O(y^7)$; positive counterterms as defined |
| U1 | positive roots p=3,4,5,6 | for each p, unique root $\delta_p$ in the bracket: p=3 in (0.15,0.22), p=4 in (0.02,0.06), p=5 in (0.005,0.02), p=6 in (0.001,0.006); report $\delta_p$ to ≥6 digits; $\kappa(V_{p,\delta_p})=0.5$ to $10^{-9}$; values expected ≈0.180722, 0.0365174, 0.0097559, 0.0029179 |
| U2 | relative counterterm budget | $\delta_p/|c_p|$ = 0.180722, 0.048690, 0.016260, 0.005836 (p=3..6); all positive; strictly decreasing with p; report percent of the Taylor coefficient |
| U3 | negative counterterm | for δ<0 and p∈{3,4,5,6}, the truncated partition integral grows without bound as L increases (10,20,40): report ratios; no normalizable branch |
| U4 | quadratic counterterm | $\delta y^2$ has no finite positive root; $\kappa$ decreases monotonically toward $1/2$ from above on δ=0,0.1,0.5,1,5,20,100; all $>1/2$; report values |
| U5 | verdict | positive cubic/quartic/quintic/sextic counterterms restore κ=1/2 at the δ_p above; negative ones non-normalizable; quadratic has no finite root; restoring 1/2 requires either the free quadratic sector or a tuned positive higher-power counterterm (codimension-1); K9 stands; no gate word moves |
| U6 | Lean boundary | K12's `TemperatureKappa` (9 theorems) remains the Lean certificate of this stretch; no new Lean theorem is claimed by K13 unless installed and verified; report total theorem/library counts |

## Declared mutation

`KAPPA13_MUTATE=1`: flip the sign of the counterterm ($\delta\to-\delta$) in the root search.
Expected: no root found in the brackets and/or κ(V_{p,δ}) does not cross 1/2; U1 fails as
declared; exits 1.

## Scope

scipy quadrature with independent mpmath 30-digit checks at the four roots and at three
quadratic points; sympy Taylor audit. Information only relative to frozen v3s; footings never
pooled.
