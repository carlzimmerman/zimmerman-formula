# Free outer pressure for hydrostatic ordinary gas

The circular-speed exclusion survives replacing the circular-orbit model for ordinary baryons with an isotropic hydrostatic component of the same total energy density. In all 1,173 native galaxy bins the isotropic outer pressure would have to exceed its local energy density to evade even the endpoint inequality. The least required ratio is **1.3054** for zero cosmological constant and **1.3056** for the native value. No dark-sector mass profile is specified. The stationary clock must be tilted throughout the annulus, and the dark energy density at its outer face must be nonnegative. [Per-cell pressure thresholds](hydro_verification/rows.json) · [Verification output](hydro_verification/stdout.txt)

## Coupled radial equations

Keep the [rotation calculation's notation and interval](RESULT.md), $l=0.35R_3$, $u=0.90R_3$. Define $P_b=8\pi Gr^2p_b/c^4$, $b_g=8\pi Gr^2 e_b/c^4=2GM'_b/c^2$, $\eta=p_b(u)/e_b(u)$, and $Y=8\pi Gr^2e_d/c^4$. Separate stress conservation of isotropic, static ordinary matter gives $\dot p_b=-(e_b+p_b)w$. Its prescribed energy density remains the native diffuse profile, with the compact baryons inside the annulus's inner boundary. The Einstein and ordinary hydrostatic equations become

$$
Y=1-(1+2w)f-\Lambda r^2+P_b,\qquad
\dot f=2wf-b_g-P_b,\qquad
\dot P_b=(2-w)P_b-w b_g,\qquad P_b(u)=\eta b_g(u).
$$

As before the tilted clock requires $\dot Y+2Y\le0$. Substituting the two differential equations gives

$$
f(l)\big[(1+2w_l)(1+w_l)+\dot w_l\big]\ \ge\
1-2\Lambda l^2+\tfrac12(1+w_l)b_g(l)+\tfrac12(5+w_l)P_b(l).
$$

The positive outer dark-energy condition gives $f(u)\le[1-\Lambda u^2+P_b(u)]/(1+2w_u)$, with equality allowed for zero dark energy. Propagating the inner lower bound outwards gives a gap $\delta(\eta)=c^2[f_{\min,\mathrm{prop}}(u)-f_{\max}(u)]$. Positive $\delta$ forces negative dark energy at $u$. Both the propagated bound and the outer bound are affine in $\eta$. Exact comparisons at the two endpoints suffice for the entire range $0\le \eta\le1$.

The interior pressure is positive even at $\eta=0$ because a gravitational gradient acts on the diffuse ordinary density. For each bin $2w<1$ on the annulus follows from bounding the cumulative target mass by its value at $u$ and the denominator in $w$ by $l$. At $p_b/e_b=1$ the outward derivative of that ratio is $1+2r/(r+r_s)-2w>0$ for NFW ordinary density. Evolving inward therefore respects $p_b/e_b\le1$ whenever $0\le\eta\le1$. The hydrostatic integral gives $p_b\ge0$ there as well. The outer range is consequently compatible with the ordinary dominant-energy condition over the tested annulus. No gas temperature, entropy distribution or sound speed is inferred.

## Numerical result

Every gap decreases strictly as $\eta$ increases. The table gives the thresholds $\eta_{\rm req}$ at which the gap formally reaches zero for the **native** cosmological constant. A threshold only permits this necessary endpoint condition. It supplies no full field solution or physical gas equation of state.

| Epoch | Bins, canonical / alternate | Threshold range, canonical | Threshold range, alternate |
|---|---:|---:|---:|
| 0 | 191 / 196 | 1.7809–9.2617 | 1.8758–10.1794 |
| 2.2 | 151 / 161 | 1.3056–3.9593 | 1.3339–4.3503 |
| 3 | 129 / 139 | 1.4320–3.8159 | 1.4683–4.1913 |
| 4.4 | 98 / 108 | 1.9200–3.5704 | 1.9789–3.9206 |

For both choices of $\Lambda$, all 1,173 gaps are positive at $\eta=0,\,10^{-4},\,1$ and hence throughout $0\le\eta\le1$. The minimum gaps over all bins at those three values are respectively $173.629,\ 173.627,\ 154.876$ $(\mathrm{km/s})^2$ for $\Lambda=0$ and $173.687,\ 173.685,\ 154.934$ $(\mathrm{km/s})^2$ for native $\Lambda$. These are metric incompatibility gaps scaled by $c^2$. In the canonical and alternate $z=0$ cells nearest $10^{10}M_\odot$, the native thresholds are 2.74954 and 3.02085.

One implementation integrates the coupled linear metric and pressure equations from the upper endpoint with DOP853. The other uses the separate exact integrating factors for hydrostatic pressure and the radial metric and evaluates the resulting integrals by 16-point Gauss–Legendre quadrature. The maximum discrepancy in a scaled endpoint gap is $1.28\times10^{-9}$ $(\mathrm{km/s})^2$ over the two end pressures and both choices of $\Lambda$. A constant-$w$, constant-$b_g$ manufactured solution has exact scaled-by-$1/c^2$ gaps $+0.0008339360$ and $-0.02293229$ at $\eta=0,1$, giving a separate check of both possible signs. The zero-baryon tilted solution and the vacuum flat-curve control in the earlier test also apply when $b_g=P_b=0$.

These limits pertain to the stated isotropic hydrostatic hypothesis and the prescribed total ordinary energy density. Nonhydrostatic flow, anisotropic ordinary stresses beyond the separately tested circular ensemble, and dark clock histories with a standing interval or time evolution require different equations. The native circular-speed curves are model targets. No observed rotation curve was regraded. [Calculation](hydro.py) · [Test contract](HYDRO_CONTRACT.md) · [Execution manifest](hydro_verification/manifest.json)
