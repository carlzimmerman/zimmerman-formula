# FROZEN CRITERIA — K10: tail dominance, Taylor truncations, and tuned non-Gaussian hits of κ = 1/2

Lane `deepseek_push/another_kappa_attempt`. Written 2026-12-17 before the formal K10 script,
Lean file (if any), note or committed numbers. **Disclosure:** exploratory scipy quadrature of
the quartic/sextic truncations and the interpolation family was run in the terminal before this
charter was frozen. The criteria below are fixed now and are not tuned to those numbers.
K9 remains the exact-Jx lane; K10 tests why its result has the opposite sign to the K8 quartic
perturbation and whether κ = 1/2 is unique to the Gaussian.

## Setup

K9's TVP-matched exact law is
$$p_{\rm Jx}(y)=\frac1Z y^2(1+y)^3e^{-3y}
=\frac1Z y^2\exp\!\big[-V_{\rm ex}(y)\big],\qquad V_{\rm ex}(y)=3\,[y-\ln(1+y)],$$
with $V_{\rm ex}$ having Taylor coefficients $3(-1)^n/n$:
$V_{\rm ex}=\frac32y^2-y^3+\frac34y^4-\frac35y^5+\frac12y^6-\frac37y^7+\frac38y^8-\ldots$
The even Taylor truncations are
$$T_{2m}(y)=\sum_{n=2}^{2m}\frac{3(-1)^n}{n}y^n,\qquad m=2,3,4,5,6,$$
so $T_4=\frac32y^2-y^3+\frac34y^4$ carries the same quadratic, cubic and quartic terms as
$V_{\rm ex}$, and $V_{\rm ex}-T_4=O(y^5)$ at the origin.
The interpolation family (same Taylor coefficients through $y^4$ for every $\lambda$)
$$V_\lambda(y)=T_4(y)+\lambda\,[V_{\rm ex}(y)-T_4(y)],\qquad 0\le\lambda\le1.$$
For each potential define $p(y)\propto y^2e^{-V(y)}$, $m_1=\langle y\rangle$,
$m_2=\langle y^2\rangle$, $\kappa(V)=\kappa_{\rm PT}\sqrt{m_2}/m_1$ with $\kappa_{\rm PT}=\sqrt{8\pi/3}/(2\pi)$.

## Criteria (PASS/FAIL fixed before formal script)

| id | criterion | PASS condition |
|---|---|---|
| T0 | algebra audit of $V_{\rm ex}$ and $T_{2m}$ | sympy coefficients $3(-1)^n/n$ exact; $V_{\rm ex}-T_4$ has zero coefficients through $y^4$ and nonzero $y^5$; $T_{2m}$ even-leading positive for $m\le6$ |
| T1 | exact K9 value reproduced by quadrature | $\kappa(V_{\rm ex})=0.514732512147\ldots$ to $10^{-9}$ (sympy exact value from K9) |
| T2 | all even Taylor truncations $T_4,T_6,T_8,T_{10},T_{12}$ | each $\kappa(T_{2m})<0.491$ and $<1/2$; report values; sign opposite to exact $J_x$ |
| T3 | interpolation family $V_\lambda$ | same Taylor through $y^4$; $\kappa(0)<0.5<\kappa(1)$; unique root $\kappa(\lambda^*)=1/2$ in $(0.9,0.96)$; report $\lambda^*$ to $\ge6$ digits |
| T4 | tail dominance | at $y=10$: $T_4(10)/V_{\rm ex}(10)>100$ (quartic grows much faster than linear $3y$); report both and large-$y$ asymptotics |
| T5 | shape monotonicity / steepness | $\kappa(\lambda)$ increases on $[0,1]$ at sampled points; report $\kappa(0), \kappa(0.5), \kappa(0.9), \kappa(\lambda^*), \kappa(0.95), \kappa(1)$ and $d\kappa/d\lambda$ near $\lambda^*$ |
| T6 | verdict | exact $J_x$ +2.95% above 1/2; finite Taylor truncations below 1/2; the tail is decisive; non-Gaussian potentials can hit 1/2 by tuning ($\lambda^*$); exact 1/2 is codimension-1 in this shape family, not Gaussian-unique; K9 stands; no gate word moves |

## Declared mutation

`KAPPA10_MUTATE=1`: replace $V_{\rm ex}$ by its quartic truncation $T_4$ everywhere.
Expected: T1 fails (exact K9 value no longer reproduced) and T3 fails (no interpolation from
$\kappa(T_4)$ to $0.5147$; root/bracket condition fails); exits 1.

## Scope

Quadrature is numerical (scipy) with an independent mpmath 30-digit check at three points;
sympy certifies the Taylor coefficients. No Lean theorem is claimed by K10; K9's Lean
`FullJxKappa` remains the exact algebraic certificate for the $c=3$ value. Information only
relative to frozen v3s; adds no parameter; footings never pooled.
