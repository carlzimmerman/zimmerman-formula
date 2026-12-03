# What cold material would have to do

In the reduced theory of [the extended field](field.md), cold matter feels Newtonian gravity from the baryons and its own mass. With ordinary matter and light both feeling the additional field, an exact rotation law on an inner annulus is possible in a spherical equilibrium. The required orbits pose a formation problem.

## Exact inner equilibrium

Use a central baryon mass \(m\), with \(r_M=\sqrt{Gm/a_0}\). At radius \(r\) the required excess mass for the exact law is
\[
H(r)=\sqrt{m^2/4+m a_0 r^2/G}-m/2.
\]
Write \(E(r)=r^2 T/G\) for the extra field's equivalent enclosed mass. Assign the cold component \(C(r)=H(r)-E(r)\). This allocation counts the additional force once. Beyond the inner domain the cold mass must turn over to respect the finite patch budget.

There is a sufficient condition for positive cold density at every finite radius. With \(V^2=\sqrt{Gma_0}\),
\[
\frac{G H'}{V^2}=\frac{r}{\sqrt{r^2+r_M^2/4}},\qquad
0\le \frac{G E'}{V^2}<\frac{r^2}{r^2+b^2}.
\]
The first expression is at least the final expression if \(2b^2\ge r_M^2/4\), by squaring. Both enclosed masses vanish at the origin. Thus \(b\ge r_M/\sqrt 8\) ensures \(C'>0\). At the \(5\times10^{10}M_\odot\) pivot \(r_M\) is about 8–9 kpc and \(b=250\) kpc.

Invert \(C(r)\) for \(r(C)\) on any such inner interval. Give each infinitesimal spherical shell randomly oriented circular orbits of specific angular momentum
\[
 j(C)^2=G[m+C]\,r(C).
\]
Phases and orientations uniform on the sphere give a stationary collisionless distribution. A shell-preserving radial displacement at fixed \(j,C\) sees potential \(j^2/(2r^2)-G(m+C)/r\) with positive second derivative \(G(m+C)/r(C)^3\) at its minimum. This proves linear radial stability to ordered shell motion with fixed baryons, and gives the exact ordinary force \(G[m+H]/r^2\). It says nothing about arbitrary collective or nonspherical instabilities. The energy needed to bind and circularize the shells and the distribution \(j(C)\) have been specified by hand. The construction also changes the baseline host used in the lensing calculation, which used the original inner \(H\). Static agreement in this construction and in the lensing calculation is therefore conditional on different cold profiles.

There is an exact way to preserve the **centered** outer shear of a host satisfying \(b\ge r_M/\sqrt 8\) whose original cold mass equals \(H\) below radius \(R_3\). Choose \(R_i<R_f<\min(R_3,R_{\rm min,lens})\) and a smooth nonincreasing taper \(a(r)\) from one at \(R_i\) to zero at \(R_f\), constant outside. Use \(H-aE\) up to \(R_3\) and the original layout beyond it. Below \(R_i\) the ordinary force is exact. Positivity of the new density below \(R_3\) follows from \(H'-aE'-a'E\ge0\). The total material budget is unchanged. The signed material redistribution has zero integral and support inside \(R_f\). Its projected surface density and cylinder mass both change by zero at every \(R\ge R_{\rm min,lens}\). This conditional construction selects two new radii by hand. It covers neither displaced projections crossing the taper nor the selection of an actual cold distribution in collapse.

## Why smooth inherited spin does not generate this equilibrium

In the idealized point-source continuation to \(r=0\), \(E=O(r^3)\), \(C\sim a_0r^2/G\) and \(j^2\sim Gmr\). It follows that
\[
 C(<j)\sim \frac{a_0 j^4}{G^3 m^2}.
\]
In the absence of the new field the exact expression is \(j^4=(Gm)^3 q(1+q)^3/a_0\), \(q=C/m\).

Suppose instead that the initially cold material has density bounded below by a positive constant near the center and smooth velocities relative to the center, vanishing there. Within initial radius \(R\) every such element has \(j\le C_1 R^2\) for some \(C_1>0\). Thus initially \(C(<j)\ge C_2 j^{3/2}\) for sufficiently small positive \(j\) and some \(C_2>0\). If all that material is retained, without torques, and circularizes in the final monopole, the two cumulative laws contradict each other. The radial numerical launches have zero angular momentum throughout. More general anisotropic distributions with eccentric orbits, removal of low-spin material, nonspherical torques and resolved baryonic cores evade the stated spin argument.

A separate obstruction holds in the same point-mass continuation for a universal static isotropic barotropic pressure. The desired density is \(\rho_c=C'/(4\pi r^2)\sim a_0/(2\pi G r)\). Hydrostatic balance requires \(dP/d\rho_c\sim Gm/r\), hence \((dP/d\rho_c)/\rho_c\to 2\pi G^2m/a_0\) at high density. Two different baryon masses require different limits of the same function. This formal Newtonian cusp test concerns the singular point-source problem. Actual extended sources, finite annuli, velocity dispersion with independent entropy or anisotropic stresses can change it.

These results identify a dynamical variable missing from radial equilibrium fits. Even a successful spherical redistribution requires an explanation for the distribution of energy and angular momentum of the cold material. A cosmological phase-space calculation would have to predict that distribution without installing \(C(r)\) or \(j(C)\) as initial conditions.
