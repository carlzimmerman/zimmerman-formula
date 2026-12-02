# Can an axisymmetric clock support a halo by rotating?

A regular real, single-valued clock whose normal inherits axial symmetry has zero covariant angular momentum on every axial orbit. If the clock scalars also inherit the symmetry, its polarization carries zero covariant angular momentum and its stress contributes no axial momentum density. In a circular stationary metric the purely azimuthal clock therefore coincides with the locally nonrotating observer. Ordinary rotating matter can drag this observer. The clock can still change the lapse and spatial metric and thereby change the orbital speeds of matter.

For a clock tilted in a meridional direction there is a further restriction if both the metric and ordinary matter are circular. A positive-charge tilted stream obeys \(s(e)=-d\,\mathrm{div}_3 s\), where \(s\) is its unit meridional direction and \(d\ge2e\). Dilution depends on the area expansion of the stream tube. This recovers the spherical bound and identifies the extra geometric measurement a disk would require.

## Closed axial orbits and the polarization equation

Use \(c=1\), signature \((-+++)\), an axial Killing field \(m=\partial_\phi\) with period \(2\pi\), and \(n_a=-\partial_a\tau/Q,\ Q>0\). On every closed orbit where \(\mathcal L_m n=0\), \(n\cdot m\) is constant. Hence

\[
 0=\oint d\tau=-(n\cdot m)\int_0^{2\pi}Q\,d\phi
 \quad\Longrightarrow\quad n\cdot m=0.
\]

This uses the positivity of \(Q\) even if it varies around the orbit. It also works on an annulus excluding the axis. Alternatively, if \(d\tau\) inherits both commuting Killing symmetries, closedness gives locally \(\tau=a t+b\phi+\psi(x^A)\) with constant \(a,b\). Single-valuedness gives \(b=0\). Allowing a multivalued clock or a circle-valued phase would change this assumption. For such a winding ansatz in the circular metric below,

\[
 Q^2=\frac{(a+\omega b)^2}{L^2}-\frac{b^2}{R^2}-g^{AB}\psi_A\psi_B .
\]

At a regular axis \(R\to0\) with nonzero finite lapse and bounded \(\omega\), every \(b\ne0\) violates timelikeness sufficiently close to the axis. A winding field on an excised domain has an inner defect or boundary. In the purely circular case its signed speed relative to the slice normal is \(-Lb/[R(a+\omega b)]\), which scales as \(1/R\) in a weak, slowly dragged exterior with \(a\ne0\).

For the following stress conclusions assume axial symmetry of \(Q,\Pi=D_iP^i\) as well. The exact polarization equation is \((1+\Gamma F')A_i+\Gamma D_iF'=\nabla_{P_i}W\), where \(A=-D\ln Q\). Its contraction with \(m\) vanishes on the left since \(n\cdot m=0\). The constitutive gradient points along \(P\) with positive factor \(K/(1-K|P|/a_0)\) for \(K|P|<a_0\), including the limit at zero. Hence \(P\cdot m=0\). Toroidal coordinate components induced by a shift can exist with these covariant components zero. [PAPER70, E1–E4 and adopted stiffness](../../../qwen_claude_field_theory/papers_2026/PAPER70_field_equations_closure_2026.tex)

Set \(K=4\pi G,\ p_d={\cal K}(Q)/(2K),\ d=P\cdot\nabla_P W\), with \(\Gamma=\gamma_L\). The on-shell stress has zero spatial energy flux in the clock frame and takes the form

\[
 T_{ab}=e\,n_an_b+p_\perp(g_{ab}+n_an_b)-d\,\widehat P_a\widehat P_b,\quad
 p_\parallel=p_d-W+\Gamma(\Pi F'-F),\quad p_\perp=p_\parallel+d .
\]

The term with \(\widehat P\) is zero at \(P=0\). In the mixed projection of E4, the coefficient of \(P_i\) is proportional to \((1+\Gamma F')n(\ln Q)+\lambda-\Gamma n(F')=0\) by E2. In the spatial projection E2 combines the directed stress terms into \(-P_i(\nabla_P W)_j\). The exact normal charge satisfies \(e+p_\perp=Q\rho_Q\). These steps hold for the quadratic kinetic function and its DBI replacement. [Full covariant current identity](../selector/SELECTOR_REGULARITY.md)

In particular \(T^a{}_b m^b=p_\perp m^a\). The clock contributes zero to the angular momentum density \(-T_{ab}u^am^b\) on **any** spacelike slice tangent to the axial orbits, with unit normal \(u\). This remains true for meridional polarization and meridional clock motion, including when circularity of the metric has yet to be established. It also gives \(J\cdot m=0\) for the shift current \(J^a=n^a\rho_Q-\lambda P^a/Q\).

## Circular metric, orbital matter and current sources

Assume a stationary circular metric with timelike slices,

\[
 ds^2=-L^2dt^2+R^2(d\phi-\omega dt)^2+g_{AB}dx^A dx^B,\qquad
 u=L^{-1}(\partial_t+\omega\partial_\phi).
\]

The meridional coordinates \(x^A\) are orthogonal to the Killing orbits, and \(R=\sqrt{g_{\phi\phi}}\) is circumference divided by \(2\pi\). If \(n^A=0\), then \(n\cdot m=0\) and future unit normalization give \(n=u\). In the symmetry-inheriting stationary ansatz one has \(\tau=at+\mathrm{const}\) and \(Q=a/L\). Its positive-charge Landau frame has no freely specifiable azimuthal speed. The polarization can still have two meridional components determined by E2. For stationary circular alignment E3 holds with \(\lambda=0\) and \(J=\rho_Q u\), whose divergence vanishes by stationarity and axial symmetry. E1–E3 leave the elliptic polarization/lapse constraint and the Einstein equations to solve.

Ordinary matter on circular orbits can carry angular momentum. For an isotropic fluid with rest energy \(\varepsilon\), pressure \(p\), and signed local speed \(v\), \(S_{\hat\phi}=(\varepsilon+p)v/(1-v^2)\) in the \(u\) frame. Two equal, oppositely rotating cold streams instead have zero net momentum, but their azimuthal stress is \(v^2\) times their measured energy density and their two meridional stresses vanish. An aligned clock with meridional \(P\) has a meridional principal pressure equal to \(p_\perp=p_\phi\). It cannot reproduce that counterrotating cold-stream stress for \(v\ne0\). Orbital pressure, scalar-clock normal motion and the velocity of ordinary tracers have distinct roles.

Write \(h_{ij}\) for the spatial metric and \(S_\phi=-u^aT_{ab}m^b\) for the **total** angular momentum density. With \(K_{ij}=(\mathcal L_\beta h_{ij}-\partial_t h_{ij})/(2L)\) and \(\beta=-\omega m\), \(K_{A\phi}=-R^2\partial_A\omega/(2L)\) and \(K^i{}_i=0\). The axial component of the Einstein momentum constraint is

\[
 \partial_A\left(\frac{\sqrt h\, R^2}{L}g^{AB}\partial_B\omega\right)
       =-16\pi G\sqrt h\,S_\phi .
\]

Only ordinary matter or an additional sector can source the right side here. With \(S_\phi=0\) pointwise, regular origin and axis, no interior boundary, and isolated decay with \(\omega\to0\), multiplying by \(\omega\) and integrating gives a vanishing positive Dirichlet integral, hence \(\omega=0\). A rotating inner boundary, external currents, ordinary counterrotating layers with local \(S_\phi\ne0\), or different boundary data require their own solution. A zero *integral* of \(S_\phi\) alone leaves differential dragging possible. [GR circular spatial geometry and momentum constraint](https://arxiv.org/abs/1003.5015)

There is a regular circular construction **to first order in ordinary angular velocity** on any smooth, isolated, spherical aligned background with lapse \(L(r)\), radial metric \(B(r)^2dr^2\) and a compact ordinary fluid. Give that fluid a small angular velocity \(\Omega(r)\). Its azimuthal momentum is \(S_\phi=(e_b+p_{t,b})r^2\sin^2\theta\,(\Omega-\omega)/L\) at linear order; \(p_{t,b}=p_b\) for a perfect fluid. All diagonal metric and material changes are even under reversal of rotation and can be held at their background values to this order. Centrifugal forces and \(K_{ij}K^{ij}\) begin at second order. E2 on the aligned leaves is unchanged, and E3 continues to hold. The remaining axial Einstein equation is

\[
 -\left(\frac{r^4}{LB}\omega'\right)'+C_b(r)\omega=C_b(r)\Omega,\qquad
 C_b(r)=16\pi G\,\frac{Br^4}{L}(e_b+p_{t,b}).
\]

With \(C_b\ge0\), regularity at the centre and zero asymptotic rotation, the homogeneous equation has only the zero solution by radial integration by parts. The regular solution of the inhomogeneous linear boundary problem has \(0\le\omega\le\max\Omega\) when \(\Omega\ge0\), by the maximum principle. Outside the ordinary current,

\[
 J=\frac{8\pi}{3}\int_0^\infty \frac{Br^4}{L}
       (e_b+p_{t,b})(\Omega-\omega)\,dr,\qquad
 \omega(r)=6GJ\int_r^\infty\frac{L(u)B(u)}{u^4}\,du .
\]

This constructs dragging of an aligned clock by ordinary rotation and gives the usual \(2GJ/r^3\) leading exterior when \(LB\to1\). It requires a regular aligned background satisfying the zeroth-order equations. The construction leaves the background radial gravitational force unchanged to linear order and supplies no rotating-clock dark halo.

## What survives of the tilted spherical result

Assume in addition circular ordinary stress, \(T^{\rm mat}_{tA}=T^{\rm mat}_{\phi A}=0\), and symmetry inheritance of all fields under time translations. The circular metric has \(G_{tA}=G_{\phi A}=0\), as follows from the simultaneous \((t,\phi)\mapsto(-t,-\phi)\) isometry. Hence the clock has no \(u\)-frame energy flux in the meridional plane. Its axial flux also vanishes, so \(u\) and \(n\) are both timelike Landau eigenvectors. They have the same eigenvalue by self-adjointness and their nonzero mutual inner product. For a nonzero meridional tilt write \(n=\gamma(u+v s)\) with \(s\) a unit meridional vector in the \(t\) slice. In the clock frame the boost direction must be a spatial eigenvector of pressure \(-e\). If \(\rho_Q>0\), \(e+p_\perp=Q\rho_Q>0\), so it must be the \(P\) direction, giving

\[
 p_\parallel=-e,\qquad d=Q\rho_Q,\qquad
 T_{ab}=-e g_{ab}+d H_{ab},\qquad H_{ab}=g_{ab}+u_a u_b-s_a s_b .
\]

Since \(p_d\ge0\), \(F\) is convex and \(F(0)=0\), one has \(e\le W\). For \(x=K|P|/a_0\), the derivative of \(K(d-2W)/a_0^2\) is \(x^2/(1-x)^2\), and the value at zero is zero. Thus \(d\ge2W\ge2e\). Projecting separate clock stress conservation along \(s\) gives

\[
 s(e)=-d H^{ab}\nabla_a s_b=-d\,D_i^{(3)}s^i,\qquad
 D_i^{(3)}s^i=\frac{\partial_A(R\sqrt{\det g_{AB}}\,s^A)}
                         {R\sqrt{\det g_{AB}}}.
\]

For the cross-sectional area \({\cal A}\) of an infinitesimal spatial stream tube, \(s(\ln{\cal A})=D_i^{(3)}s^i\). Along a diverging tube \({\cal A}^2 e\) is nonincreasing. Spheres have \({\cal A}\propto r^2\), recovering the \(r^{-4}\) energy bound. In flat cylindrical geometry, radially directed tubes of constant vertical width have \({\cal A}\propto R\), giving only an \(R^{-2}\) bound. Converging tubes can increase in energy density. These examples evaluate the geometric condition; they supply no self-consistent disk solution. Even with reflection symmetry, an equatorial rotation curve alone does not fix the off-plane divergence. [Spherical stationary branch](../mixed_stationary/RESULT.md) · [Spherical rotation-curve test](../mixed_rotation/RESULT.md)

Meridional flow also has a kinematic restriction. In the invariant ansatz \(n^A=-g^{AB}\psi_B/Q\), so \(\psi\) strictly decreases along any segment with nonzero meridional velocity. Smooth, closed meridional clock streamlines cannot supply a circulation pattern. On the positive-charge tilted branch even the *local* meridional shift-charge flux vanishes in the circular frame. To see this, set \(C=(1+\Gamma F')/Q\) and \(P=p\,\gamma(s+v u)\) with signed \(p\). E2 gives \(\nabla_P W=Q D C\), \(\lambda=Q n(C)\), and stationarity gives \(u(C)=0\). Thus \(\rho_Q=d/Q=p\gamma s(C)\), while \(J\cdot s=\gamma v\rho_Q-p\gamma n(C)=0\). These stationary results leave time-dependent delivery open.

## What ordinary frame dragging could do to a measured speed

On a reflection plane take \(R\) as radial coordinate wherever it increases. For a freely moving circular tracer define the signed speed measured by \(u\) as \(v=R(\Omega-\omega)/L\). The radial geodesic equation \(\partial_Rg_{tt}+2\Omega\partial_Rg_{t\phi}+\Omega^2\partial_Rg_{\phi\phi}=0\) gives

\[
 v^2-\frac{R^2\omega'}L v-\frac{R L'}{L}=0,\qquad
 v_++v_-=\frac{R^2\omega'}L,\qquad
 v_+v_-=-\frac{R L'}{L}.
\]

Oppositely rotating circular tracers at the same radius could in principle separate the lapse force from differential dragging, given their locally referred speeds and orbital geometry. An observed line-of-sight velocity requires inclination and redshift modeling. An exactly constant lapse permits one zero-speed root and only one nonzero signed root.

For a scale estimate outside a compact ordinary current, reinstate SI units. In the weak, stationary, slow-motion limit on a nearly Euclidean isolated background, the dragging speed vector at leading order is \(\mathbf V=(4G/c^2)\int \rho_b\mathbf v_b/|\mathbf x-\mathbf x'|\,d^3x'\), with \(|V_\phi|=R|\omega|\) on the equator. This follows by linearizing the preceding momentum constraint, or harmonic-gauge linearized Einstein equations. Assume \(M_b=\int\rho_b\), \(|\mathbf x'|\le a<R\), \(|\mathbf v_b|\le v_b\), and zero total linear momentum as for an axisymmetric azimuthal current. The clock can change the geometry entering higher orders. [Primary post-Newtonian field equations](https://arxiv.org/pdf/1510.03131#page=4)

Subtract \(1/R\) inside the current integral. The absolute kernel difference is bounded by \(1/(R-a)-1/R\). The difference of its radial derivatives is bounded by \((R-a)^{-2}-R^{-2}\) by integrating the Hessian norm \(2/|\mathbf x-\mathbf x'|^3\) along the source displacement. With \(C_b=4GM_b v_b/c^2\), this gives finite-radius bounds on the **leading weak-field terms**, including all source current multipoles,

\[
 |R\omega|\le C_b\left[\frac1{R-a}-\frac1R\right],\quad
 |R^2\omega'|\le C_b\left[
 R\left(\frac1{(R-a)^2}-\frac1{R^2}\right)+\frac1{R-a}-\frac1R\right].
\]

For the illustrative inputs \(M_b=10^{11}M_\odot,\ a=5\ {\rm kpc},\ v_b=200\ {\rm km\,s^{-1}}\), at \(R=30\ {\rm kpc}\) these bounds are **0.02553 m/s** for \(R|\omega|\) and **0.08168 m/s** for \(|R^2\omega'|\). The latter bounds the magnitude of the signed speed sum at this order (\(L\simeq1\)). At a given lapse force supporting a 200 km/s orbit, the leading shift of each root is at most **0.04084 m/s**. These are source-size and weak-field bounds for the stated example. An extended rotating disk requires integration over its actual current, and a relativistic central boundary or an imposed external shift changes the hypotheses. [Equation and numerical checks](check.py)

The result excludes a freely spinning, regular symmetry-inheriting single clock as the source of a galaxy's net angular momentum. An aligned non-spherical polarization can still modify the lapse force. Meridional solutions require the spatial tube geometry, polarization equation, Einstein equations and boundary data. A noncircular metric, meridional ordinary stresses, or fields whose stress alone inherits the symmetry change the hypotheses of the meridional branch calculation.
