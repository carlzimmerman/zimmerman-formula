# A regulated polarization potential gives healthy vacuum modes

There is a local parameter point with **positive kinetic and gradient energies for all seven propagating modes in empty Minkowski spacetime**. The tensor and both wave fronts are luminal. The two vector modes and one scalar frame mode have squared speeds within \(2.1\times10^{-16}\) of unity, from below. With the high-acceleration Newton constant used to calibrate the galaxy law, its stationary unscreened constitutive relation is exactly the native one for \(g/a_0\ge0.001\). The lowest positive acceleration from central velocities in the archived SPARC rotation tables is \(0.00709a_0\) across the two calibrations. At \(g=a_0\) the new frame modes slow to about \(10^{-4}c\). Their emission by moving matter and the dynamics of reaching the standing solution are open.

## One covariant modification and its Newton constant

Keep the [even-frame wave action](../RESULT.md), ordinary minimal matter coupling, independent unit vector, and the original smooth divergence stiffness with \(F_\Pi'(0)=F_\Pi''(0)=0\). Keep their physical normalizations in terms of \(G_m\), the Newton constant measured in the high-acceleration limit. Use \(G_b=bG_m,\ b=1-H/2\) in the Einstein term. Add to its curvature integrand
\[
 H a^a a_a-c_2\theta^2-2c_1\omega_{ab}\omega^{ab},
 \quad \theta=\nabla_a u^a,\quad \omega_{ab}=h_a{}^c h_b{}^d\nabla_{[c}u_{d]} .
\]
Use \(H=c_1=10^{-8}\), \(c_2=H/(1-2H)\), and \(\eta=H^3\). The shear coefficient vanishes. Before eliminating polarization the Einstein–æther convention gives \(c_3=-c_1,\ c_4=H-c_1=0\). The independent vector can carry vorticity. Substitution of a hypersurface normal before variation changes the mode count.

Change just the scalar function \(\mathcal W(p)\) in \(P\cdot a-\mathcal W(|P|)\). Introduce \(x=|a|/a_0\) and a dimensionless flux \(f\). Define the potential by the increasing parametric relation
\[
 p(x)=\frac{a_0}{4\pi G_m}[x-f(x)],\qquad
 \mathcal W'(p(x))=a_0x,\quad \mathcal W(0)=0 .
\]
The static unscreened constraint is \(\nabla\cdot[b\boldsymbol g-4\pi G_b\boldsymbol P]=4\pi G_b\rho\). Consequently a spherical system obeys \(g_{N,m}/a_0=f(x)\). The bare \(H a^2\) term exactly absorbs the change from \(G_m\) to \(G_b\). It also supplies a lower bound on the acceleration kinetic matrix when the polarization susceptibility becomes small. At \(p\) above the join both the polarization and \(\mathcal W'\) equal their original values. There is a constant potential offset whose magnitude in units \(a_0^2/(4\pi G_m)\) is \(1.1250\times10^{-13}\), the integral of the flux change. The comparison here concerns a constitutive relation. A nonspherical galaxy with nonzero polarization gradients or altered boundary conditions still requires a field solve.

## Positive regulator with exact matching

The native flux is \(f_n=x^2/(1+x)\). Choose a join \(t=10^{-3}\) and an inner interval \(e=10^{-10}\), both in units of \(a_0\). Let \(d_0=1-\eta\). Start with \(f(0)=0\). On \([0,e]\) set \(f'=d_0\), then interpolate \(f'=w d_0+(1-w)f_n'\) on \([e,2e]\), using \(w=S(2-x/e)\), \(S(y)=35y^4-84y^5+70y^6-20y^7\). Let \(M=\int_0^{2e}(f'-f_n')dx\), with \(0<M<2e\). Beyond \(2e\) use \(f_n'\), except on \([t/2,t]\), where one subtracts
\[
 (2M/t)\,630s^4(1-s)^4,\qquad s=2x/t-1 .
\]
This bump integrates to \(M\). It follows that \(f=f_n\) identically for all \(x\ge t\). The interpolation is convex as a combination of slopes. On the compensating interval the slope is at least \(f_n'(t/2)-(2M/t)630/256>0.0009985\). Throughout \(0<f'<1\), hence also \(0<f/x<1\) for \(x>0\). Both acceleration susceptibilities and the radial Legendre Hessian are positive. Near zero \(\mathcal W''=4\pi G_m/\eta\) is finite and very large. Thus the change retains a regular auxiliary polarization in the quadratic vacuum action.

This construction gives up monotonicity of the *ratio* \(f(x)/x\). With \(f/x\) near unity at the origin and \(f(t)/t=t/(1+t)\), a nondecreasing ratio cannot achieve this matching. The isolated far-field force becomes inverse square again for \(x\le e\). Its normalization differs from \(G_m\) by one part in \(10^{24}\). Neither acceleration marking the return is inferred from a measurement. The 3,391 raw positive rotation points in 175 files have \(V_{\rm obs}^2/R\) between \(8.0211\times10^{-13}\) and \(1.9215\times10^{-8}\ {\rm m\,s^{-2}}\). Their central values do not bound every point of a disk’s field or every other observational probe. [Inputs and output](results.json)

## Vacuum and polarized principal symbol

For the vacuum calculation take \(\Lambda=0,\Psi=P=0\) and constant \(u\). The equivalent linear Einstein–æther acceleration coefficient is \(C_0=H+2b\eta\). Two tensor modes have speed 1, two transverse vector modes have squared speed \(c_1/C_0\), and the scalar mode has squared speed
\[
 \frac{c_2(2-C_0)}{C_0(2+3c_2)} .
\]
Both Cartesian wave components retain canonical positive-energy kinetic terms and luminal characteristics. The unit-norm and polarization multipliers add no propagating mode in this vacuum. The spin-dependent expressions agree with the Einstein–æther formulas specialized to \(c_{13}=0\). [Oost, Mukohyama and Wang, sections II–III](https://arxiv.org/pdf/1802.04303)

For the full directional test, freeze a stationary local background with \(\Psi=0\), zero expansion and twist, and zero projected polarization divergence. Include a nonzero acceleration and eliminate its local algebraic polarization perturbation. Its acceleration Hessian in curvature units has eigenvalues
\[
 C_\perp=H+2b(1-f/x),\qquad C_\parallel=H+2b(1-f').
\]
In particular \(H\le C<2I\) as quadratic forms, with \(H\) denoting \(HI\) in this inequality. In a spatial gauge with longitudinal tilt zero, denote the curvature perturbation by \(\zeta\), lapse perturbation by \(n\), and transverse covariant tilt by \(v\). At nonzero wavenumber the longitudinal shift is auxiliary. Its terms are \(-6\dot\zeta^2+4\dot\zeta\,\Delta\sigma-c_2(3\dot\zeta-\Delta\sigma)^2\); elimination leaves \(A\dot\zeta^2,\ A=6+4/c_2\). Eliminating the Einstein transverse shift gives no extra tilt term. Write \(\parallel k\) derivatives as primes. Before eliminating \(n\), the remaining terms are
\[
 2\zeta'^2+4n'\zeta'+(\dot v+\hat k n')^TC(\dot v+\hat k n')
 -c_1|v'|^2 .
\]
For an angle \(\vartheta\) between \(k\) and \(a\), write \(c=C_{kk}\), \(m=(C_\parallel-C_\perp)\sin\vartheta\cos\vartheta\), \(E=C_\perp C_\parallel/c\), and \(D=4/c-2\). The transverse polarization outside the \(k,a\) plane has squared speed \(c_1/C_\perp\). The in-plane tilt and curvature roots \(z=(\omega/k)^2\) obey
\[
 (Az-D)(Ez-c_1)-4(m/c)^2 z=0 .
\]
The mixed term in the reduced action is \(-4(m/c)\zeta'\dot v_{\rm in}\) up to the choice of transverse axis. The Hamiltonian expressed in velocities has coefficients \(A,E,C_\perp,D,c_1>0\); the mixed term cancels from the energy. The polynomial has two real positive roots since its sum is positive and its product is \(Dc_1/(AE)>0\), with discriminant at least \((A c_1-E D)^2\). Equality gives a decoupled crossing. Both tensor modes remain luminal because the acceleration, expansion and twist perturbations have no principal transverse-traceless components here.

The metric cone bounds these frame cones in **every direction**. On a real plane-wave covector the \(n'\) equation minimizes the displayed square plus \(4n'\zeta'\). Replacing \(C\) by \(HI\) lowers that quadratic form for every trial \(n',v,\zeta\), hence also for its minimum. At \(C=HI\) the reduced scalar and vector dispersion forms are positive multiples of \((\omega/k)^2-1\) for the chosen \(c_1,c_2\). For \(|\omega/k|>1\) the actual reduced form is positive definite, so it has no characteristic there. At \(k\parallel a\) and \(k\perp a\) the mixed term vanishes and the scalar squared speed reduces to \(c_2(2-c)/[c(2+3c_2)]\). At \(x=1\), the axis-aligned frame speeds range from \(7.0711\times10^{-5}c_{\rm light}\) to \(1.4142\times10^{-4}c_{\rm light}\). The script checks the roots against a direct first-order companion matrix in 3,230 cases.

The high-acceleration floor matters. If the normalization is omitted and \(C_\parallel=2/(1+x)^2\), the vector for \(k\perp a\) and tilt along \(a\) exceeds the metric speed for \(x>\sqrt{2/H}-1=14141.14\). The scalar for \(k\parallel a\) crosses there too. The bare covariant acceleration term and the adjustment of the Newton normalization remove that counterexample. In backgrounds where the projected polarization divergence is nonzero, the second derivative of its stiffness can enter the principal constraint. The directional proof used its exact vanishing at zero divergence. It does not cover that separate coupled system.

There is an obstruction to making both vector polarizations exactly luminal throughout the galaxy law with a single isotropic vorticity operator. For \(k\perp a\) their squared speeds are \(c_1/C_\parallel\) and \(c_1/C_\perp\). At a stationary, twist-free point this is true even if \(c_1\) is a function of acceleration, since derivatives of that function multiply the background twist. Both speeds equal unity only if \(f'=f/x\), which on an interval forces \(f\propto x\). For the native flux at \(x=1\), the ratio \(C_\perp/C_\parallel\) is approximately two. Imposing metric causality leaves at least one vector polarization at or below approximately \(0.7072c_{\rm light}\) there, even allowing a locally optimized \(c_1(x)\). A physical radiation bound additionally requires the mode’s emission coupling to the moving source.

## Solar System, cosmology and the competing construction

For constant coefficients with \(c_{13}=0\), the preferred-frame parameters are \(\alpha_1=-4C\) and \(\alpha_2=C(C+2c_2C-c_2)/[c_2(2-C)]\). The infinitesimal vacuum expansion gives \(-4.0\times10^{-8}\) and \(1.0\times10^{-24}\). The high-acceleration constant-coefficient limit gives \(-4.0\times10^{-8}\) and zero. These lie inside the cited Solar System bounds \(10^{-4}\) and \(10^{-7}\). For finite moving sources the transition region and its exterior matching must be calculated. Plugging an arbitrary local value of \(C\) into the constant-coefficient PPN formulas is unjustified. The low-acceleration response, calibrated laboratory response and homogeneous Friedmann normalization obey
\[
 G_{\rm vac}/G_m=b/(1-C_0/2)=1/(1-\eta),\qquad
 G_{\rm cos}/G_m=b/(1+3c_2/2)=1-2H .
\]
The change in the Friedmann coefficient is \(-2\times10^{-8}\); the full matter perturbations and abundance have not been propagated for this action. [PPN and gravitational constants](https://arxiv.org/pdf/1802.04303)

[AEK1](../../../../../closure_2026_11_28/AEK1_aether_kinetic_law_frame/RESULT.md) established the \(C=2\) pole for the unmodified zero-acceleration response. A positive constant acceleration coefficient added to that response takes \(C\) above 2. Here the changed low-acceleration potential removes the pole before adding the bare coefficient. AEK1 also found the standing front folded in every frozen cell and that no single speed met its formation and web conditions. The present calculation supplies neither formation nor a third-caustic mechanism. The very slow frame modes in a galaxy motivate an emission calculation with their actual coupling and polarization stiffness. Strong-field pulsar sensitivities, the moving Solar System quadrupole, strong-coupling scales and well-posedness away from the stipulated backgrounds remain open. [Parameter and cone checks](check.py) · [Frozen numerical scope](CONTRACT.md)
