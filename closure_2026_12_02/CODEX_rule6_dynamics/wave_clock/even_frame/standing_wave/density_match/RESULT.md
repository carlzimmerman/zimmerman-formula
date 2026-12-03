# How far below the cosmic mean must a vacuum repair change the wave energy?

Suppose the proposed repair preserves the algebraic D0 wave energy above a chosen matching density, has zero vacuum energy in this matter sector and has nonnegative charge susceptibility (convex energy as a function of charge). An isolated stationary wave reaching the cosmic field amplitude at a maximum with escape speed at most 600 km/s requires modifying the energy below approximately **0.756 times today's cosmic charge density**. At 1,000 km/s the corresponding threshold is **0.270**. More precisely, at every positive density *below* that threshold the new energy must exceed the original D0 value. At 450 km/s the condition already conflicts with preserving the present cosmic energy. These are conditions on a material function, with the escape speed at the amplitude maximum as input. [Tested constitutive repair](../constitutive/RESULT.md) · [Exact numerical values](results.json)

Let $I$ be proper charge density, $q_v=E'(0^+)$ the vacuum chemical potential, $\delta=\lambda^{-1/2}$ and $x=I/(2\mu^2\delta)$. Convexity and $E(0)=0$ imply $E(I)/I\ge q_v$. At a positive maximum of the stationary amplitude the radial equation requires the proper phase rate to reach at least the local algebraic rate $q_g$, provided the radial kinetic coefficient and fixed-rate force multiplier are positive. Isolation gives $|\Omega|\le q_v$ relative to a unit lapse at infinity. Combining these facts gives $E(I)/I\ge Nq_g$ at every positive density, where $N=\sqrt{1-(v_{\rm esc}/c)^2}$ is the lapse at the maximum. The target $q_g=q_D(I_0)$ here denotes reaching the amplitude whose D0 circular charge is today's $I_0$. [Stationary equation](../RESULT.md)

If the new energy equals the original at a density $I$, then the native mean rest energy must obey
\[
 \frac{E_D(I)}I=1+\delta\frac{x}{1+\sqrt{1+x^2}}\ \ge Nq_g .
\]
Set $r=(Nq_g-1)/\delta$. For $0<r<1$, the exact inverse gives $x\ge 2r/(1-r^2)$. Values $r\le0$ give no lower bound, and $r\ge1$ precludes matching at any finite positive density. Below the inferred limit even the size of the required departure is bounded, $[E(I)-E_D(I)]/I\ge Nq_g-E_D(I)/I$. The lower bound does not select a unique shape. [Calculation](check.py)

| Escape-speed ceiling at the maximum (km/s) | Minimum matching density in units of $I_0$ | Minimum increase in $E/I$ at $0.1 I_0$ (parts per million) |
|---:|---:|---:|
| 450 | 1.344 | 13.48 |
| 525 | 0.988 | 13.08 |
| 550 | 0.900 | 12.93 |
| 600 | 0.756 | 12.61 |
| 700 | 0.555 | 11.88 |
| 800 | 0.424 | 11.05 |
| 1,000 | 0.270 | 9.05 |

The table uses the canonical calibration and $q_g=q_D(I_0)$. The numerical file separately evaluates both calibrations with $q_g=q_D(1000 I_0)$ and in the saturation limit. At 600 km/s the saturated thresholds are 0.7585 and 0.7582 on the two calibrations. A successful local modification can preserve the homogeneous history for $I\ge I_0$ and still necessarily change the material energy at considerably lower density. Testing how that change affects voids would require evolving perturbations or structure formation with the new energy function. No measured void observable enters the bound.
