# Self-gravitating infall with one conserved wave charge

With the actual orientation-even wave and its original unregulated polarization frame, a finite contracting universe can accumulate \(3.10549\times10^{11}\,M_\odot\) of charge inside a fixed 74.551 kpc sphere in **0.647–1.124 Gyr**. This establishes finite-time transport into an aperture. Separately, an isolated *inhomogeneous* launch supplies regular initial data for the self-gravitating equations. At the same comparison radius its enclosed charge is initially 3.022% of the target and its inward flux is \(1.356\times10^{10}\,M_\odot/{\rm Gyr}\). The homogeneous solution has no third material fold. The inhomogeneous data have not been evolved through the first focus.

## Isolated inhomogeneous Cauchy data

Choose the archived cloud charge \(M_c=1.1248008\times10^{12}\,M_\odot\), scale \(L=234\) kpc and ordinary pressureless baryon mass \(M_c/5.41\). Use \(\Lambda=0\). The comparison galaxy supplies only the diagnostic aperture \(R_*=74.5510654\) kpc and charge \(C_*=3.1054909\times10^{11}\,M_\odot\). The cloud has about 7.38 times the comparison galaxy's compact baryon mass. The orbit of its clock and its inward velocity are new initial data, distinct from the previously simulated Schrödinger–Poisson cloud. [Cloud stock and comparison](../../cold_fold/RESULT.md) · [Native reference aperture](../../../delivery/run/result.json)

In the local frame prescribe proper charge density \(\rho_J=\rho_c\exp[-r^2/(2L^2)]b(r/L-6)^2\). The cutoff \(b\) decreases from one to zero on \([0,1]\), with \(b'=-630x^4(1-x)^4\) there, and extends constantly on both sides. Normalize the compact cloud to precisely \(M_c\). The ordinary density is \(\rho_J/5.41\). In the archival wave units set \(I=I_0\rho_J/\rho_{\rm cos}\), \(q=1+X/\sqrt{1+\lambda_DX^2}\), \(X=I/(2\mu^2)\), and \(Y=I/q\). In the hypersurface normal \(n\) and its proper radial direction \(D_\ell\), specify

\[
u=n,\qquad f=\sqrt Y,\qquad D_nf=0,\qquad
D_n\tau=q,\qquad D_\ell\tau=0,\qquad P=a_u=0 .
\]

These data have \(z=1,s=0\) where the wave is present, hence exactly the intended Noether density and zero spatial phase current relative to \(n\). Their momentum density vanishes. The wave energy in archive units is \(E_D(I)+(D_\ell f)^2/(2m^2)\). All wave-dependent frame-force terms tangent to the slice vanish at launch. The normalization multiplier absorbs the normal frame variation. The polarization and its first normal derivative vanish there. The Cartesian wave and its derivatives are regular at the edge of the support. The spatially varying proper phase rate is admissible Cauchy data even though the initial spatial phase is constant. [Independent frame action](../../frame_action/RESULT.md) · [Orientation-even coefficients](../RESULT.md)

Let \(U=n(r)\), \(B\,dr=d\ell\), with extrinsic curvature convention \(K_{ij}=-\tfrac12\mathcal L_n\gamma_{ij}\). In geometric units the spherical constraints with zero normal-frame momentum reduce to

\[
 M'=4\pi r^2 e_{\rm total},\quad B^{-2}=1+U^2-2GM/r,\quad
 K^\theta{}_\theta=-U/r,\quad K^r{}_r=-U'.
\]

Take \(U=-\sqrt{2GM/r}\) throughout the occupied region \(r\le7L\), so \(B=1\) and the charge normalization uses exactly the Euclidean volume. Between \(7L\) and \(8L\) multiply \(U\) by \(b(r/L-7)\) in vacuum. Outside, \(U=0\), \(B^{-2}=1-2GM_\infty/r\). This produces a regular center and a standard asymptotically flat spatial end with total mass \(1.3329095\times10^{12}\,M_\odot\). The Hamiltonian constraint can also be checked directly using \({}^{(3)}R=-2[(B^{-2}-1)/r^2+(B^{-2})'/r]\). The numerical finite differences of the constraint data give normalized maximum residuals \(2.38\times10^{-6}\) and \(1.97\times10^{-7}\), including the vacuum transition. The wave gradient contributes \(3.15\times10^{-6}\,M_\odot\) at launch at \(m=10^{-20}\) eV. These are exact-data formulas with numerical quadratures. They do not establish well-posedness of the full nonlinear Einstein–frame equations in vacuum. [Spherical gravitational mass variables](https://doi.org/10.1103/PhysRev.136.B571) · [Original frame's vacuum limitation](../../frame_action/RESULT.md)

In areal coordinates let the lapse be one initially and let the radial shift be \(\beta=-U\). The conserved charge inside any moving sphere obeys

\[
\dot C(R)=4\pi B R^2 I_{\rm phys}(\dot R+\beta)-4\pi N R^2 j_{\hat r,\rm phys}.
\]

At the fixed comparison radius \(U c=-35.8214\) km/s and \(j_{\hat r}=0\), so \(\dot C=0.043652\,C_*/{\rm Gyr}\). This is a nonzero physical inward flux at fixed areal radius. Extrapolating this instantaneous rate would not determine an arrival time.

The vector and wave also start to develop relative motion. With spherical \(u\) as the hypersurface normal, proper radial polarization \(P\), \(b_P=1+\Gamma F_P'(\Pi)\) and \(U=D_u r\), its projected frame equation reads

\[
b_P(D_u P+2U P/r)=-\frac{\alpha\epsilon Y}{2K}g(z)l'(s)(D_u\tau)(D_\ell\tau).
\]

In the derivation the normal polarization multiplier \(\ell=\Gamma D_u F_P'\) cancels \((D_u b_P)P\). The remaining radial expansion cancels between \(P_b\nabla_a u^b\) and \(\nabla_b(b_P u^bP_a)\); the two angular expansions give \(2U/r\). At launch \(D_u(D_\ell\tau)=D_\ell q\), so

\[
D_u^2(2KP)=-\alpha\epsilon Yq D_\ell q,\qquad
\frac{D_u j_{\hat r}}{I}=-(1+\alpha\epsilon)\frac{D_\ell q}{q}.
\]

Both point outward where the Gaussian falls. At \(R_*\) the two evaluations are \(+2.315\times10^{-32}\ {\rm kpc}^{-3}\) and \(7.59\times10^{-6}\) of the local \(GM/(r^2c^2)\) acceleration. The sign is determined by the wave's density gradient. Holding \(P=0\) and enforcing perfect dust motion for all times would discard these terms.

The radius initially enclosing \(C_*\) is 269.053 kpc. A pressureless, marginally bound comparison, assigning the same initial gravitational mass to dust shells before focusing, has \(R(t,q)=q[1-t/t_f(q)]^{2/3}\), \(t_f(q)=2q/[3|U(q)|]\). Its central focusing time is 1.33621 Gyr, before the 1.38108 Gyr that the outer supplying shell would require to reach \(R_*\) by that formula. Any earlier crossing would further shorten the single-stream domain. Continuing the dust formula after the central focus cannot deliver a resolved third fold. The earlier cold and Schrödinger runs have different field equations and launch velocities. [Earlier fold simulations and tracer distinction](../../cold_fold/RESULT.md)

For evolution through focus the charge observable above can be evaluated for a radius determined by a separately evolved collisionless baryon sheet, counting the \(5\to7\) stream boundary of its signed radial map. Such a sheet or passive congruence must be specified and carried in phase space through crossing. The Cartesian wave itself remains the only dark source. A calculation with the full time-dependent radial wave, frame, Einstein constraints and a resolved ordinary matter sheet is still needed to determine that radius and distinguish a moving aperture from inward flux there. The benchmark de Broglie wavelength at the stock's 144 km/s velocity scale is about 8.4 pc, compared with its 234 kpc scale; a collisionless limit through the focus has no error bound here.

## A finite-time positive control in the full homogeneous equations

For a different, exactly symmetric construction put the same charge stock, central proper density and comoving baryon ratio in a flat FLRW three-torus. Its initial physical side is 586.551 kpc. Choose \(a_i=1\), the contracting Friedmann branch, \(u\) comoving, \(P=0\), \(D_n f=0\) and the positive circular rate precisely at launch. The scale factor and wave amplitude then evolve together. Homogeneity consistently suppresses spatial frame forces, and conservation gives \(I=I_i/a^3\) for the exact evolving wave, regardless of the instantaneous phase rate or radial oscillations. [Full same-action homogeneous equations](../../cosmology/even/RESULT.md)

The following inequalities cover its finite contraction without numerically stepping every Compton period. With \(T=(D_n f)^2/(2m^2)\), \(E=T+IQ-L\), \(p=T+L\), one has \(E+p=2T+IQ\ge0\). Also

\[
E-p=2V+\alpha Yq^2[zF'(z-1)-F(z-1)]>0.
\]

Indeed the bracket equals \(1+[(z-1)-1]/\sqrt{1+(z-1)^2}\ge1-\sqrt2\) and \(2V\ge Y\). The upper bound \(L(Y,Q)\le(1+.05)YQ^2/2-(1-.05 q_s^2)Y/2\) gives the fixed-charge Legendre bound \(E\ge c_* I\), \(c_*=\sqrt{(1-.05q_s^2)/(1+.05)}=0.951181\). These apply at arbitrary radial kinetic energy. On the contraction, energy conservation and \(p\le E\) give \(E\le E_i/a^6\).

Let \(H_f^2=(8\pi G/3)\rho_{J,i}(c_*+1/5.41)\) in mass-density units. The flat Friedmann equation then bounds the rate throughout the contraction:

\[
H_f a^{-3/2}\le -H\le |H_i|a^{-3},\qquad H_i=-0.498925\ {\rm Gyr}^{-1}.
\]

On any compact interval bounded away from \(a=0\), the energy bounds keep \(f,D_n f,Q\) finite and \(f>0\), while the phase inversion has strictly positive derivative. The homogeneous ODE consequently continues to \(a_*\). At the fixed physical \(R_*\) the initial charge is \(F C_*\) with \(F=0.03115144\); the target occurs at \(a_*=F^{1/3}=0.314649\). The ball remains embedded in the torus since its physical half-side then is 92.279 kpc. Integration yields

\[
\frac{1-F}{3|H_i|}\le t_*\le\frac{2(1-\sqrt F)}{3H_f},
\quad 0.64729\ {\rm Gyr}\le t_*\le1.12385\ {\rm Gyr}.
\]

Thus the full finite-mass field can carry sufficient conserved charge into a fixed galaxy-sized sphere under gravitational contraction. This is a homogeneous, finite collapsing universe. It has no early-universe growing-mode normalization, isolated galaxy, exterior rotation curve, or ordered third baryon caustic. [Reproducible calculation](check.py) · [Values and hashes](results.json)
