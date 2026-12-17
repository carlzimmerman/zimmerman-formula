# K10 — tail dominance: Taylor truncations of `J_x`, the sign of the κ shift, and tuned non-Gaussian hits of 1/2

Lane `deepseek_push/another_kappa_attempt`. Charter `FROZEN_CRITERIA_K10.md` committed alone
(`6f482e9d43`). Script `kappa10_tail.py` **7/7 PASS** (exit 0); MUTATE (`KAPPA10_MUTATE=1`,
replace exact $V_{\rm ex}$ by $T_4$ everywhere) **3/7**, T1/T3 fail as declared (T5/T6 also
fail because the interpolation collapses), exit 1. No Lean claim in K10; K9's
`FullJxKappa.lean` remains the exact algebraic certificate for the $c=3$ value.

**Verdict: `TAIL-DOMINATED`.** The finite Taylor truncations of the K9 potential all give
$\kappa<1/2$ (opposite to the exact law), because they grow quartically/eighth-power while the
exact $V_{\rm ex}=3[y-\ln(1+y)]$ grows only linearly ($3y-3\ln y$). The exact $J_x$ heavy tail
is what lifts $\kappa$ to $0.5147325$ (+2.95%). Keeping exactly the same Taylor coefficients
through $y^4$ but tuning the tail terms gives a non-Gaussian family that crosses $\kappa=1/2$
at $V_{\lambda^*}=T_4+\lambda^*(V_{\rm ex}-T_4)$ with $\lambda^*=0.937348$. So exact 1/2 is
not unique to the Gaussian: it is codimension-1 fine-tuning in shape space; $J_x$ at
$\lambda=1$ is not tuned and lands at +2.95%.

## 1 · Why K8's quartic perturbation and K9's exact law have opposite signs

K9's TVP-matched exact law is $p_{\rm Jx}(y)\propto y^2e^{-V_{\rm ex}(y)}$ with
$$V_{\rm ex}(y)=3[y-\ln(1+y)]
=\frac32y^2-y^3+\frac34y^4-\frac35y^5+\frac12y^6-\frac37y^7+\ldots$$
(sympy audit T0: coefficients $3(-1)^n/n$ exact). Its even Taylor truncations are
$$T_{2m}=\sum_{n=2}^{2m}\frac{3(-1)^n}{n}y^n.$$

| potential | $\kappa$ | sign vs 1/2 |
|---|---|---|
| exact $J_x$, $V_{\rm ex}$ | **0.514732512** | $+0.01473$ (+29,465 ppm) |
| $T_4=\frac32y^2-y^3+\frac34y^4$ | 0.490581258 | $-0.00942$ |
| $T_6$ | 0.486876584 | $-0.01312$ |
| $T_8$ | 0.485017431 | $-0.01498$ |
| $T_{10}$ | 0.483935961 | $-0.01606$ |
| $T_{12}$ | 0.483242572 | $-0.01676$ |

All five truncations lie **below** $1/2$ and approach the generalized-Gaussian $p\approx6,8,\ldots$
values from the $p>2$ side (suppressed tails lower the rms/mean ratio), whereas the exact
function is above $1/2$. The reason is tail growth (T4): at $y=10$,
$T_4(10)=6650$ while $V_{\rm ex}(10)=22.806$ (ratio $291.6$); asymptotically
$T_4\sim \frac34y^4$ but $V_{\rm ex}\sim3y$ — the full $J_x$ has a much heavier linear tail.
A Taylor expansion through any finite even order cannot decide the sign of the shift.

## 2 · The tuned family: same Taylor through $y^4$, different tail

Define
$$V_\lambda(y)=T_4(y)+\lambda\,[V_{\rm ex}(y)-T_4(y)],\qquad 0\le\lambda\le1.$$
Since $V_{\rm ex}-T_4=O(y^5)$, every member has exactly the same quadratic, cubic and quartic
Taylor terms of $J_x$ (T3 audit). Yet:

| $\lambda$ | 0 | 0.5 | 0.9 | $\lambda^*=0.937348$ | 0.95 | 1 |
|---|---|---|---|---|---|---|
| $\kappa$ | 0.490581 | 0.492408 | 0.498040 | **0.500000** | 0.500978 | 0.514733 |

The root is unique in $(0.9,0.96)$: $\lambda^*=0.937348254\ldots$; at the root
$\dd\kappa/\dd\lambda\approx0.0686$. Thus a non-Gaussian potential with the identical
low-order Taylor data can hit exactly $1/2$ — but only at a tuned tail admixture. The exact
$J_x$ ($\lambda=1$) lies $0.0627$ above the tuned point and gives $+2.95\%$.

## 3 · Consequences

- **K9 stands:** the exact nonlinear $J_x$ one-point law gives $0.5147325\ne1/2$; equality forces
  $\pi=630016/189225$ rational (Lean `FullJxKappa`).
- **K8's quartic derivative sign is not contradictory:** it describes a different tail class
  (finite quartic truncation, $\kappa$ decreases); the full $J_x$ linear tail reverses the sign.
  Taylor-only arguments cannot decide whether a non-Gaussian deformation raises or lowers $\kappa$.
- **Exactness of $1/2$ is not mathematically equivalent to Gaussianity** if arbitrary tuning is
  allowed; it is equivalent to Gaussianity within the single-shape families (generalized
  Gaussians, K6 integer grid) and to a codimension-1 condition in a two-tail shape space.
- **TVP-1 remains load-bearing:** the natural $J_x$ at $\lambda=1$ misses $1/2$ by $+2.95\%$;
  only a tuned completion (or the free quadratic sector) returns it.
- Frozen v3s unchanged: $\kappa=1/2$ FITTED; no gate word moves; footings never pooled.

## 4 · Files and reproduction

- `FROZEN_CRITERIA_K10.md` (`6f482e9d43`).
- `kappa10_tail.py`, `kappa10_tail.out`, `kappa10_tail_MUTATE.out`, `kappa10_results.json`,
  `kappa10_results_MUTATE.json`.
- `build.sh` updated to run K10 normal and MUTATE.
