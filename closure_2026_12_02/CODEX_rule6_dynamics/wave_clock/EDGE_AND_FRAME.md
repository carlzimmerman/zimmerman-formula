# What a smooth charged wave can mark

## An edge of finite thickness

In the local semiclassical model of a simple outer fold, the ray density diverges on its occupied side and the wave intensity is proportional to $\mathrm{Ai}(s)^2$. Here $s=(r-R_f)/\ell$ with the Airy length $\ell>0$ fixed by the local wave action and the fold derivatives. At an outer circular ridge $R_f(\mu)=R_*-d\mu^2$ to leading order, with $\mu$ the cosine of the polar angle. Assume smooth nonzero weight, negligible incoherent background in this component, and $\ell\ll d,R_*$. Extending the narrow contributing range of polar coordinates to the line, the normalized angular mean with respect to the classical inner plateau is

$$
 D(s)=2\int_{-\infty}^{\infty}\mathrm{Ai}(s+y^2)^2\,dy
     =\int_{2^{2/3}s}^\infty\mathrm{Ai}(t)\,dt,
 \qquad s=(r-R_*)/\ell .
$$

The product identity replaces each squared Airy function by an integral of one Airy function at $2^{2/3}(s+y^2+v^2)$. The combined integral covers a half plane. Polar coordinates in that plane and the change of variable $t=2^{2/3}(s+v^2+y^2)$ give the second expression. The integrals are absolutely convergent for fixed $s$. This result concerns a *single* wave fold with the stated geometry. The fully coupled galaxy need not realize that geometry. [NIST DLMF, Eq. 36.9.2](https://dlmf.nist.gov/36.9.E2) · [Classical geometric limit](../curvature_clock/angular_fold/RESULT.md)

The mean density at the geometrical edge is **one third** of the inner plateau. The first inner maximum reaches **1.27435** times that plateau at $s=-1.47292$. The outermost 90% and 10% crossings are **1.36553 Airy lengths** apart. A finite wave therefore rounds the ideal sharp joint and shifts the apparent location according to the estimator. The same calculation applies at any simple outer fold with this ridge geometry. It supplies no preference for the third. [Direct quadrature and checks](edges.py) · [Values](edges.json)

## Can the wave stress define the missing time direction?

In units with $m=c=1$, consider an exact free massive complex scalar in flat spacetime,
$$
 \psi=e^{-it}+e^{-i\gamma t}\left[-\cos(kx)/\gamma
             +a\sin(kx)+ib\sin(ky)\right],
 \quad \gamma=5/4,\quad k=3/4,\quad a=b=1/20 .
$$

Every Fourier component has positive frequency, and $\gamma^2-k^2=1$. If the term in brackets is $U=A+iB$, then $|U|\le\sqrt{\gamma^{-2}+a^2+b^2}$. The field amplitude exceeds 0.1968 at every time and place. On the launch slice $t=-2\pi$, the normalized temporal component of the conserved current is $j^0=1+\gamma|U|^2-(1+\gamma)B\ge71/80$. Its spatial components obey $j_x=(1-B)A_x$, $j_y=A B_y$. They satisfy $|j_x|\le17/25$, $|j_y|\le1/24$, so this current is future timelike everywhere on the slice. A homogeneous additional spatial coordinate can be taken periodic, as can $x,y$.

At $t=x=y=0$, the field is $1/5$, its time derivative is zero, and its other derivatives are $\partial_x\psi=3/80$ and $\partial_y\psi=3i/80$. The charge current is spacelike, with $j_y=3/400$ and $j^0=0$. The two real gradients span a positive-definite spacelike plane. Their Gram determinant is strictly positive, so this property holds in an open spacetime neighborhood. A boost in the common transverse $(t,z)$ plane fixes the field, both gradients, the metric and the scalar stress tensor. A covariant rule using just these inputs would have to give a normal invariant under that boost. The only fixed vectors lie in the spacelike $(x,y)$ plane. Equivalently, this stress tensor has a degenerate timelike eigenspace and its energy eigenvectors do not select a unique future unit normal.

This is a local obstruction to a universal scalar-first-derivative or stress-tensor replacement for the polarization frame. Extra fields, curvature data beyond the scalar stress, a preferred cosmological history or a different coupling change its assumptions. An additional exact amplitude-completed D0 test shows that the phase current itself can leave the timelike domain from regular launch data in the interacting scalar theory. These examples are fixed-metric scalar solutions. They supply no coupled positive-charge Form B galaxy. [Interacting field and native polarization variation](covariant/RESULT.md) · [Direct frame check](edges.py) · [Lean boost and launch bounds](../WaveClock.lean)

## A necessary radius if the third fold is born at the centre

Suppose that the two masses being compared are the actual positive spherical gravitating masses. Write $B=M_b(<r)$, $C=M_c(<r)$ and $A=a_0/G$. The adopted acceleration law requires cold mass $C_*$ given by $C_*(C_*+B)=A B r^2$. If $C\ge C_*$ then $A r^2\le C+C^2/B$. If the cold mass stays bounded by $K r^3$ and the enclosed baryonic mass stays above $b r^3$ with $K,b>0$, then
$$
 r\ge\frac{A}{K+K^2/b}.
$$
Consequently a third radius growing continuously from zero cannot immediately carry the exact law's mass if both bounds hold uniformly during its birth. A singular central cold component, a fold born off-centre, or a central baryon cavity can invalidate the hypotheses. Earlier soliton calculations already tested how a smooth core misses the target inner profile. This inequality gives a finite bound for any such core and the timing implication for a fold born at zero. The implication also applies at any sufficiently small interior radius if the exact Rule 6 profile is required down to the centre. It is no exclusion of approximate agreement over observed finite radii. [Earlier soliton gate](../../../campaign_fresh_gravity/CFG119_fdm_soliton/README.md) · [Lean radius and birth implications](../WaveClock.lean)
