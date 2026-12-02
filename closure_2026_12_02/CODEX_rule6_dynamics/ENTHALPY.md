# How much gravitational redshift can the conserved charge support?

A standing clock with a specified outer density cannot span an arbitrary gravitational potential difference inside a galaxy. The available redshift is determined by the same kinetic equation of state that governs the cosmological charge. A direct test on the native XJ1 profiles excludes the nucleosynthesis-compatible quadratic clock in every one of 1,173 model cells under the matching assumptions below. The nonlinear clock KR1 D0 fails this necessary test in 1,029 cells. Cells where the bound allows the target still need a field solution. [Numerical results](enthalpy_run/result.json) · [Computation](enthalpy_window.py)

## The two conditions on the target

Work on the positive-density branch of a shift-symmetric clock whose kinetic action has $\mathcal K''(Q)>0$ throughout the integration interval, with a differentiable inverse of its derivative. Normalize $\mathcal K(1)=\mathcal K'(1)=0$ and take $Q>0$. Write $n$ for the kinetic shift-charge density in rest-mass units. It is a positive constant times $I=\mathcal K'(Q)$. This calculation tests two requirements simultaneously.

1. The specified cumulative cold mass is the proper **total conserved charge** $C(r)$. On an aligned static clock leaf, its divergence contribution is the outward boundary value of $4\pi r^2(1+\gamma F')P_s/Q$, in $c=1$ units. Assume a regular inner flux, nonnegative kinetic charge throughout the ball, and an outward or zero boundary term at $l=0.65R_3$. Then $\int_{r<l} n\,dV\le C(l)$. On $[0.5R_3,l]$ assume $n\ge n(l)$ and that the proper volume is at least the Euclidean spherical-shell volume $V$. This holds, for example, in an aligned clock with inward-increasing $Q$, positive enclosed mass and the usual untrapped areal metric with nonnegative cosmological constant. It follows that $n(l)\le n_{\max}=C(l)/V$. Using the shell gives a deliberately generous upper bound. [Exact charge identity](junction/THIN_LAYER.md)
2. The circular-speed target on $[l,u]$, $u=0.90R_3$, has $v_c^2/r=G(M_b+C+B_d)/r^2$, including the native diffuse baryons $B_d$. In a static metric $ds^2=-N^2c^2dt^2+\cdots+r^2d\Omega^2$, the local circular-geodesic speed satisfies $v_c^2=c^2r\,d\ln N/dr$. The model target for the lapse work is therefore $\mathcal W=\int_l^u v_c^2\,dr/r$. The numerical value is the work of the native weak-field circular-speed profile. It is an imposed observable to be reproduced. In a different relativistic solution, a mass assignment alone does not fix that observable.

## Equation-of-state identity

For the barotropic kinetic sector, the dimensionless adiabatic derivative is $c_{\rm ad}^2/c^2=I/(Q\mathcal K'')=d\ln Q/d\ln n$. This is a thermodynamic identity and need not equal a wave speed in the coupled gravity system. An aligned clock has $QN$ constant. If the outer kinetic-charge density at $u$ is at least the cosmological value $n_{\rm ref}$ at the same epoch, a necessary condition for reproducing the target is

$$
  \mathcal W\le c^2\ln\frac{Q(n_{\max})}{Q(n_{\rm ref})}
       =\int_{\ln n_{\rm ref}}^{\ln n_{\max}} c_{\rm ad}^2\,d\ln n .
$$

Through cosmological shift conservation, the same density interval is traversed between $z$ and $1+z_{\max}=(1+z)(n_{\max}/n_{\rm ref})^{1/3}$. Near $M_b=10^{10}M_\odot$ at $z=0$, the canonical and alternate profiles need **4,415 and 4,776 $(\mathrm{km/s})^2$**. They require a logarithmic-density rms adiabatic speed of at least **20.79 and 21.52 km/s** across intervals reaching $z=29.1$ and $30.1$. The project's forest test uses 13 km/s **at $z=2$**. The integral bound cannot turn that point constraint into a constant ceiling over the whole interval. It instead indicates the size of the departure that another kinetic function would need.

At the same two cells the quadratic clock at its nucleosynthesis mass allows $6.23\times10^{-7}$ and $6.89\times10^{-7}$ $(\mathrm{km/s})^2$. The softer DBI D0 clock allows **597.35 and 597.11 $(\mathrm{km/s})^2$**. The integrated adiabatic derivative was checked by independent quadrature against the closed-form inversion in all cells. The input cosmic density is F1A's fitted rest charge. The clock energy, charge and measured work are distinct throughout this comparison. [Fitted clock](../../closure_2026_11_08/KR1_running_k_mass/RESULT.md) · [Original kinetic family](https://arxiv.org/html/2404.06584v2#S4.SS3.SSS3)

| Epoch | Cells, canonical / alternate | Quadratic insufficient | D0 insufficient |
|---|---:|---:|---:|
| 0 | 191 / 196 | 191 / 196 | 118 / 125 |
| 2.2 | 151 / 161 | 151 / 161 | 151 / 161 |
| 3 | 129 / 139 | 129 / 139 | 129 / 139 |
| 4.4 | 98 / 108 | 98 / 108 | 98 / 108 |

## A restriction on replacing the entire kinetic function

One can bound part of the integral without specifying the functional form. Use KR1's $M^2=Q^2\mathcal K''/2$. On the cosmological branch,

$$
\frac{d(-1/Q)}{dI}=\frac{1}{2M^2}.
$$

If $M\ge m=630.957\,{\rm Mpc}^{-1}$ continuously over the charge interval corresponding to $3\le z\le1100$, the increase of $-1/Q$ there is at most $\Delta I/(2m^2)$. The published project check sampled 200 redshifts. The continuous inequality is a further premise for a general function, or follows from monotonicity and the lower endpoint bound. Require also KR1's upper recombination energy per rest charge $1+\varepsilon$ at $z=1100$, $\varepsilon=10^{-3}$. With energy in normalized units $E(I)=QI-\mathcal K$ one has $dE/dI=Q$ and $E(I)\ge I$. Its supporting tangent implies $Q(I_s)\le 1+\varepsilon/(1-I_s/I_{\rm rec})=:Q_*$. On the part of the allowed density interval above cosmic $z=3$, the maximum work is thus bounded by

$$
-c^2\ln\bigl[1-Q_* \Delta I/(2m^2)\bigr].
$$

Use $I_s=I_0[1+\max(z,3)]^3$, $\Delta I=I(n_{\max})-I_s$. The log argument is strictly positive on every tested cell. At $z=3$ the bounds are already insufficient in **16 of 129 canonical and 24 of 139 alternate** model cells. In the near-$10^{10}M_\odot$ pair they allow 2,611 / 2,914 versus 5,215 / 5,745 $(\mathrm{km/s})^2$ required. This is a conditional incompatibility for any smooth normalized barotropic function with those matching, growth and abundance properties. At $z=4.4$ this general bound excludes no cells. At $z=0$ at least 4,291 / 4,640 $(\mathrm{km/s})^2$ in the near-$10^{10}M_\odot$ examples would have to come from the part below the cosmic $z=3$ density. Cosmological redshifts here label densities of the same equation of state; they do not specify when the galaxy assembled. [KR1 growth and abundance criteria](../../closure_2026_11_08/KR1_running_k_mass/FROZEN_CRITERIA.md)

If an outer region is depleted in **kinetic** charge, the lower endpoint of the integral changes. Outward total conserved charge alone does not fix that endpoint. Nonstationarity, nonradial motion, a modified current, or another relation between cold charge and circular speed also alters the assumptions. These are calculations on the prescribed halo model. No new observational grading is assigned. [Execution manifest](enthalpy_run/manifest.json) · [Lean implications](MixedHalo.lean)
