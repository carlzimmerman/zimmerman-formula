# Can a tilted clock reproduce the circular speed with freely varying dark mass?

The physical circular-speed target and the ordinary baryon profile alone exclude a continuously tilted stationary clock on $0.35R_3\le r\le0.90R_3$ in **all 1,173 uncapped XJ1 galaxy bins**, subject to the stress and energy conditions below. This calculation leaves the dark-sector mass, pressure and conserved charge profiles free. The metric cannot remain consistent with nonnegative dark energy density at the outer endpoint. The same conclusion holds with zero cosmological constant and with the native flat-cosmology value. [Per-cell results](verification/rows.json) · [Verification output](verification/stdout.txt)

## Assumptions and necessary conditions

Use untrapped stationary spherical areal coordinates, positive lapse $N$, and radial metric $B^2=1/f$. The measured circular speed of a timelike geodesic obeys

$$
w(r)=v_c^2(r)/c^2=d\log N/d\log r.
$$

Require zero clock Killing-energy flux and radial tilt on the entire open interval, with regular one-sided values and derivatives at its endpoints. The [stationary action calculation](../mixed_stationary/RESULT.md) then gives $p_{r,d}=-e_d$, $p_{t,d}=-e_d+d$ and $-r e_d'\ge4e_d$. This last inequality remains valid for signed $e_d$ on the open interval. Require $e_d(u)\ge0$ at the outer endpoint. This is a local requirement on *dark energy density*, independent of its proper conserved charge.

Define the ordinary baryon energy density by $e_b=c^2M_b'(r)/(4\pi r^2)$ on this annulus. The compact central mass has zero derivative there. The native diffuse ordinary baryons have their specified radial density and zero radial pressure. Their anisotropic stress is consistent with being on locally circular orbits with isotropically distributed orbital planes. In particular their separate radial conservation equation gives $p_{t,b}=w e_b/2$. Different ordinary radial stresses or a different ordinary mass profile change the metric test. The circular-speed target is the native weak-field acceleration on these bins. It is a model observable and has not been measured across this annulus for every system.

Write $\dot h=dh/d\log r$ and $b_g=2GM'_b/c^2$. The dimensionless quantity $Y=8\pi G r^2 e_d/c^4$ follows from the radial Einstein equation. The time-time equation evolves $f$:

$$
Y=1-(1+2w)f-\Lambda r^2,\qquad \dot f=2wf-b_g .
$$

Indeed the time-time equation for the total energy is $8\pi Gr^2(e_b+e_d)/c^4=1-f-\dot f-\Lambda r^2$. Subtracting the known $b_g$ yields the second relation. The dark-sector derivative condition $\dot Y+2Y\le0$ now supplies an inner bound. Combining it with nonnegative outer $Y$ gives

$$
f(l)\ge\frac{1+(1+2w_l)b_g(l)/2-2\Lambda l^2}{(1+2w_l)(1+w_l)+\dot w_l},
\qquad
f(u)\le\frac{1-\Lambda u^2}{1+2w_u}.
$$

The denominator on the left is positive in every native bin and is checked in code. For $T(r,u)=2\int_r^u w(s)\,ds/s$, the exact radial propagation is

$$
f(u)=f(l)e^{T(l,u)}-\int_l^u b_g(r)e^{T(r,u)}\,dr/r .
$$

Its coefficient on the unknown inner data is positive. Use the smallest allowed $f(l)$ and call $\Delta_f$ the propagated lower value minus the outer upper bound. A strictly positive $\Delta_f$ excludes every choice for the metric integration constant if $e_d(u)\ge0$. Even without demanding positivity, every such inner datum forces $Y(u)\le-(1+2w_u)\Delta_f<0$. The table gives $\Delta_f c^2$ in $(\mathrm{km/s})^2$. This scales a gap between two dimensionless metric requirements. Its ratio to $v_c(l)^2$ is not a fractional error in a measured circular speed.

## Numerical test

The code selects the same native XJ1 haloes as the TFD1 uncapped grid at each footing and epoch. At each radius $w=G[M_{b,\mathrm{compact}}+C_{\mathrm{target}}(r)+B_{\mathrm{diffuse}}(r)]/(rc^2)$ is used solely to specify the circular curve. Neither Einstein equation fixes actual dark mass to $C_{\rm target}$. The radial ordinary density comes from $B'_{\rm diffuse}=A r/(r+r_s)^2$ for the native NFW-shaped ordinary component. The two endpoint accelerations are checked against the native cumulative primitives, the derivative at $l$ against independent perturbed evaluations, and the mass at $R_3$ against the actual XJ1 table. Physical radii are in kpc, $c=299792.458$ km/s, and $G$ is native kpc $(\mathrm{km/s})^2/M_\odot$.

The native cosmology uses $h=0.6736$, $\Omega_m=0.3137721026737606$ and $\Lambda=3H_0^2(1-\Omega_m)/c^2=1.03932739649\times10^{-13}$ kpc$^{-2}$. It is common to the two acceleration calibrations. Both runs use the same circular-speed target. The code propagates $f-1$ to retain accuracy for weak fields. An analytic integral of $w$ gives the integrating factor, and a separate DOP853 integration computes $f(u)-1$ directly without that primitive or integrating factor.

| Epoch | Bins, canonical / alternate | Minimum gap at $\Lambda=0$, canonical / alternate | Minimum gap at native $\Lambda$, canonical / alternate | Minimum native $\Delta_f c^2/v_c(l)^2$, canonical / alternate |
|---|---:|---:|---:|---:|
| 0 | 191 / 196 | 173.629 / 190.845 | 173.687 / 190.903 | 0.65145 / 0.66142 |
| 2.2 | 151 / 161 | 210.462 / 231.252 | 210.465 / 231.255 | 0.53770 / 0.53886 |
| 3 | 129 / 139 | 219.166 / 240.733 | 219.167 / 240.734 | 0.50565 / 0.50635 |
| 4.4 | 98 / 108 | 232.730 / 255.569 | 232.731 / 255.569 | 0.38460 / 0.38564 |

For the $z=0$ bins nearest $10^{10}M_\odot$, the native gaps are $9,993.91$ and $10,981.82$ $(\mathrm{km/s})^2$. The maximum difference between integration methods is $1.34\times10^{-10}$ $(\mathrm{km/s})^2$ over the two full runs.

## Controls and interpretation

* **Flat circular speed in vacuum.** With $b_g=\Lambda=\dot w=0$, the two conditions require $(u/l)^{2w}\le1+w$. The largest ratio is $(1+w)^{1/(2w)}<\sqrt{\mathrm e}$ for $w>0$. The code tests both sides of the exact threshold at $w=0.001$.
* **Action-sourced tilted solution.** The $\mu_K=0$ solution with $P_s=C/r^2$ from the stationary derivation has $p_{r,d}=-e_d$, $e_d=W(K|C|/r^2)>0$ and $f=N^2=1-2Gm/r$ in vacuum at $\Lambda=0$. Using $G=c=1$, $l=1$, $u=0.90/0.35$, $a_0=0.1$, $r_*=\sqrt{K|C|/a_0}=0.77$, and $m(l)=0.06$, its computed gap is **$-0.00531253$**. The known physical $f(l)=0.88$ and $f(u)=0.95225349$ meet both inequalities, and exact metric propagation reproduces $f(u)$. An integration constant for its positive $Q$ can be chosen so the clock is tilted throughout this bounded annulus.

A standing interval inside this annulus breaks the propagation equation for the tilted branch across the combined domain. The calculation also leaves open evolving halos, a different velocity target, radial ordinary pressure support, a compensating material energy flux, and a negative outer dark-energy density. It does not select a caustic, determine a halo assembly history, or independently score galactic data. The formal result concerns the existence of a stationary, continuously tilted solution in the specified class.

Sources are the [covariant action](../../../closure_2026_11_06/QX17_covariant_field_equations/RESULT.md), its [general-stiffness variation](../../../closure_2026_11_07/QX17D_blend_field_equations/RESULT.md), [XJ1's mass prescription](../../../closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface/xj1_lib2.py) and the [TFD1 mass selection and native units](../../../closure_2026_11_29/TFD1_third_caustic_dynamics/evolution/check.py). The numerical contract and checks are in [CONTRACT.md](CONTRACT.md), [check.py](check.py) and the [execution manifest](verification/manifest.json).
