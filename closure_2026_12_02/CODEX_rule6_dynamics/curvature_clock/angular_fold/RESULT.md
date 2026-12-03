# A density jump from averaging an axisymmetric material fold

An ordinary cold fold can give a finite jump in the **spherically averaged density** when its maximum radius occurs along an angular ridge. A positive equatorial ridge at a radial maximum gives the sign of 690 of the 1,173 archived XJ1 galactic joins. The other 483 have an outward increase. The construction predicts a quadrupole in an individual halo and loses its sharp jump when the ridge splits into isolated nondegenerate maxima.

## A count-once construction

In a physical annulus take angular coordinates $\mu=\cos\theta,\phi$ and material label $s$, with $s^2$ in length units. Keep the angular labels fixed. At the designated snapshot let

$$
r=R_f(\mu)-s^2,\qquad R_f=R_{\max}-d\mu^2,\qquad 0<d<R_{\max}.
$$

Each direction has an ordinary fold at $s=0$. Assign the smooth positive label measure $A r(s,\mu)^2\,ds\,d\Omega$ with $A>0$. Its pushforward gives the local pair density $\rho_f=A/\sqrt{R_f-r}$ on the occupied side and zero on the other. Each of the distinct labels $s=\pm\sqrt{R_f-r}$ contributes once. A smooth taper away from the annulus can give the sheet finite total mass. A constant positive mass per $ds\,d\Omega$ instead gives the same result multiplied by $1/r^2$.

Write $x=R_{\max}-r$ and $\langle f\rangle=(4\pi)^{-1}\int f\,d\Omega$. For $0<x<d$,

$$
\bar\rho_f=\int_0^{\sqrt{x/d}}\frac{A\,d\mu}{\sqrt{x-d\mu^2}}
=\frac{\pi A}{2\sqrt d}.
$$

For $x<0$ the mean vanishes. For $x>d$ where the local sheet formula extends, it is $(A/\sqrt d)\arcsin\sqrt{d/x}$. The interior one-sided mean at $R_{\max}$ adds a finite positive jump to a background with a continuous angular mean. Reflecting the construction, $r=R_{\min}+d\mu^2+s^2$, gives a positive density increment on the outside. This second example requires a radial minimum of the material map, while the archived third surface is identified by a radial maximum. Neither orientation fixes the rank or occupation. The cumulative increases by $4\pi R_{\max}^2\bar\rho_f h+O(h^2)$ in an inner band of width $h$. The occupied angular fraction shrinks as $\sqrt{h/d}$ at the edge.

Substituting $\mu=\sqrt{x/d}\sin u$ gives $\langle\mu^2\rho_f\rangle/\bar\rho_f=x/(2d)$. With $P_2=(3\mu^2-1)/2$ the normalized quadrupole moment is $-1/2+3x/(4d)$. Under the Legendre convention $\rho_\ell=(2\ell+1)\langle P_\ell\rho\rangle$, the inward jump in $\rho_2$ is $-5/2$ times the one in $\rho_0$ for this ridge and a background with continuous quadrupole. Stacking randomly oriented axes removes the mean quadrupole. The underlying density is angle dependent.

## A triaxial control

Let $R_f=R_{\max}-d\mu^2-b(\phi)(1-\mu^2)$, where $b=\epsilon(1-\cos 2\phi)$ and $0<2\epsilon<d$. This is smooth on the sphere, including the poles. Only two antipodal points reach $R_{\max}$. For $0<x<d$ the meridian integral gives

$$
\bar\rho_f=\frac{\pi A}{2}\left\langle
  \frac{\mathbf 1_{b(\phi)<x}}{\sqrt{d-b(\phi)}}
\right\rangle_{\phi}.
$$

The fraction of allowed azimuths near the edge is $(2/\pi)\arcsin\sqrt{x/(2\epsilon)}$. For every fixed $\epsilon>0$ the mean approaches zero as $A\sqrt{x/(2d\epsilon)}$. The two limits $x\downarrow0$ and $\epsilon\downarrow0$ do not commute. A bin with depth much greater than $2\epsilon$ can conceal this rounding.

## Native jumps and amplitudes

The archive gives $h=\rho_{\rm in}/\rho_{\rm out}$ and $t=\rho_{\rm out}/\rho_{\rm ref}$, with $\rho_{\rm ref}$ the **unscaled** reference cold halo density at the same $R_3$. If the fold pair supplies the entire jump against a continuous background, the signed value of $(A/\sqrt d)/\rho_{\rm ref}$ is $(2/\pi)t(h-1)$. A negative value requires the opposite orientation for a positive pair. The native monopole determines the ratio of occupation to angular spread and leaves each individually free.

| Redshift | Canonical inward / outward increase | Alternate inward / outward increase |
|---:|---:|---:|
| 0 | 153 / 38 | 164 / 32 |
| 2.2 | 64 / 87 | 76 / 85 |
| 3 | 49 / 80 | 61 / 78 |
| 4.4 | 56 / 42 | 67 / 41 |

| Footing | Native $\log_{10}(M_b/M_\odot)$ at $z=0$ | $R_3$, kpc | $(\rho_{\rm in}-\rho_{\rm out})/\rho_{\rm ref}$ | Signed $(A/\sqrt d)/\rho_{\rm ref}$ |
|---|---:|---:|---:|---:|
| Canonical | 9.396821 | 33.145 | +0.487509 | +0.310358 |
| Canonical | 10.462329 | 75.261 | −0.051154 | −0.032566 |
| Alternate | 9.396699 | 33.136 | +0.665253 | +0.423513 |
| Alternate | 10.462206 | 75.234 | +0.069698 | +0.044371 |

The census includes each native slow, galaxy-layout row at the four listed redshifts. Repeated grid points and alternative calibrations do not estimate an observed halo fraction. The archived independent analytic-slope census agrees in all eight groups, and a second analytic evaluation checks the four native finite-difference amplitudes. The closest slope ratio to unity is separated by $1.94\times10^{-4}$. [Native cells](../../../../reviews/claude_closure_review_2026_11_29/rule6/transport_check.json) · [Analytic counts](../../../../closure_2026_11_29/TFD1_third_caustic_dynamics/orbit_run/results.json) · [Four-edge check](../../../../reviews/claude_closure_review_2026_11_29/rule6/junction_check.py)

## Scope and checks

TFD2 proved the positive sheet's $\sqrt h$ mass obstruction for a common spherical fold radius. TFD1 constructed a step from an inverse-square-root orbital energy weight using the same Abel integral. A local search of repository Markdown, Python and TeX found no earlier use of the equatorial radius ridge to generate the XJ1 monopole. The angular construction realizes the weight geometrically and supplies its quadrupole and triaxial controls. An instantaneous sheet need not arise from the clock action. The two full radial profiles, charge budget, energy, velocity distribution, selected radius and five-to-seven stream transition all require independent dynamics. [Earlier spherical fold](../../../../closure_2026_11_29/TFD2_stream_crossing_support/fold/RESULT.md) · [Earlier orbital construction](../../../../closure_2026_11_29/TFD1_third_caustic_dynamics/ORBITS.md)

From the repository root, run `python3 -B closure_2026_12_02/CODEX_rule6_dynamics/curvature_clock/angular_fold/check.py`. Quadrature reproduces the monopole and quadrupole formulas to $2.5\times10^{-16}$ on the tested grid. The triaxial means at $x/\epsilon=10^{-5}$ are within $1.2\times10^{-6}$ relative of the leading asymptote across all three deformations. [Script](check.py) · [Contract](contract.json) · [Results](run/results.json) · [Verified computation manifest](run/manifest.json)
