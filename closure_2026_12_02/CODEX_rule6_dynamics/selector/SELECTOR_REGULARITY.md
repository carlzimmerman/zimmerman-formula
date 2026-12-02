# What the clock action permits at a positive-charge fold

In the finite-μ quadratic Newtonian theory, finite local internal energy excludes an ordinary positive-weight material fold at a nonzero radius. The exclusion holds for every split between kinetic and polarization charge. With the DBI kinetic term, a fold-shaped positive charge density can have finite energy. In fact it satisfies the exact spherical initial constraints on one side of its singular radius. Neither result establishes how far a smooth infall solution evolves or selects a crossing radius.

## Exact restrictions on a regular clock leaf

Use \(c=1,\ K=4\pi G,\ \Gamma=KL_\star^2/2>0,\ \Pi=D_iP^i\). Write \(D={\cal K}'(Q)/(2K)\) for the kinetic charge and \(U(P)=\partial_P W(K|P|)=KP/(1-K|P|/a_0)\) for the signed radial polarization force. The stiffness \(F\) vanishes for \(\Pi\le0\), is convex, has \(F''(0)=0\), and equals \(\Pi^2/2\) at \(\Pi\ge b=\rho_{\rm DE}\). The source action includes \(P\cdot A-W-\Gamma F\), with \(A=-D_i\ln Q\). The normal observer measures the exact energy and normal shift charge

\[
 e=QD-\frac{{\cal K}(Q)}{2K}+W+\Pi+\Gamma F,\qquad
 \rho_Q=D+\frac{(1+\Gamma F')\Pi+P\cdot\nabla_P W}{Q}.
\]

The second identity uses the polarization equation E2 in E3. Expanding \(\nabla_m[(1+\Gamma F')P^m]\) gives \((1+\Gamma F')(\Pi+P\cdot A)+\Gamma P\cdot D F'\). E2 replaces the last two terms involving \(A\) and \(D F'\) by \(P\cdot\nabla_P W\). The full conserved current also has the spatial term \(-\lambda P^m/Q\). [PAPER70, E1–E4 and adopted blend](../../../qwen_claude_field_theory/papers_2026/PAPER70_field_equations_closure_2026.tex) · [Implementation of the inactive branch](../../../closure_2026_11_06/BL3_blend_3d/bl3.py)

Let \(\ell\) be proper outward distance on a spherical leaf. E2 gives the exact first integral in differential form

\[
 \frac{d}{d\ell}\left(\frac{1+\Gamma F'(\Pi)}{Q}\right)=\frac{U(P)}{Q}.
\]

Suppose an annulus has finite proper width, \(0<Q_{\min}\le Q\le Q_{\max}<\infty\), and \(K|P|\le(1-\epsilon)a_0\) for some \(\epsilon>0\). Starting at a regular point with finite \(F'\), the integral bounds \(F'\) above. Since \(F'(\Pi)=\Pi\) above \(b\), it bounds \(\Pi_+\) as well. The negative branch contributes \(\Pi/Q\le0\) to the normal charge. For quadratic \({\cal K}=\mu^2(Q-1)^2\), \(D=\mu^2(Q-1)/K\) is bounded on this interval. The normal charge therefore has a finite upper bound. The same conclusion for a family of leaves requires uniform bounds, including the reference \(F'\). For DBI it also requires staying away from the upper kinetic cap. This exact argument concerns normal charge. A velocity gradient or the extrinsic curvature can become singular while the charge stays finite.

## Energy required by a material fold in the Newtonian theory

In the weak-field evolution \(h=Q-1\), \(N=D+\Pi\) is the charge density transported by the clock, and the constitutive equation is \(-\partial_r h+\Gamma\partial_rF'=U(P)\). At fixed \(N\) the local internal energy functional has density \(W+\Gamma F(\Pi)+V(D)\), with \(V'(D)=h(D)\). For the quadratic clock let \(\alpha=K/\mu^2>0\). Then \(V(D)=\alpha D^2/2\). The same formula for \(V\) is exact for the quadratic normal kinetic energy above \(D\). [Weak-field reduction and variational functional](../mixed_evolution/RESULT.md)

Writing \(X_+=\max(X,0)\), convexity and the exact outer branch give \(F(\Pi)\ge\Pi_+^2/2-b^2/2\). Since \(W\ge0\) and \(N_+\le |D|+\Pi_+\), weighted Cauchy–Schwarz gives

\[
 W+\Gamma F(\Pi)+\frac{\alpha D^2}{2}
 \ \ge\ \frac{\alpha\Gamma}{2(\alpha+\Gamma)}\,N_+^2-\frac{\Gamma b^2}{2}.
\]

For a smooth mass label \(a\) with nonzero positive mass per label, a nondegenerate fold \(r-r_c\propto(a-a_c)^2\) at \(r_c>0\) has one-sided density \(N\propto |r-r_c|^{-1/2}\). Its mass integral is finite, and its squared-density integral diverges logarithmically because the area tends to \(4\pi r_c^2>0\). A generic first interior contact \(J=\partial r/\partial a\sim A(t_*-t)+B(a-a_c)^2\), \(A,B>0\), already costs diverging energy *before* the contact. Locally \(\int N^2\,dV\) is proportional up to positive bounded factors to \(\int da/J\sim (t_*-t)^{-1/2}\). At the contact \(N\propto |r-r_c|^{-2/3}\).

Thus a uniformly bounded internal energy on the annulus precludes either prescribed material profile in this reduced theory. The finite-μ coefficient can be very small, and the bound supplies no minimum shell width or maximum pointwise density for general initial data. Other singularities, including finite-density shocks, central concentration with a different area measure, and zero-charge clock focusing, require separate analysis. Also the exact covariant density is \(\rho_Q\) above; use of \(N=D+\Pi\) at an arbitrarily singular surface is a statement about the Newtonian equations.

## Finite-energy DBI data satisfying the spherical constraints

Put \(q=Q-1,\ q_m=\lambda_D^{-1/2}\), and keep \(\alpha=K/\mu^2\). The kinetic law and its energy above rest are

\[
 \frac{{\cal K}}{2K}=\frac{q_m^2}{\alpha}\left(1-\sqrt{1-q^2/q_m^2}\right),
 \qquad
 D=\frac{q}{\alpha\sqrt{1-q^2/q_m^2}},\qquad
 V(D)=\frac{q_m^2}{\alpha}
 \left[\sqrt{1+(\alpha D/q_m)^2}-1\right].
\]

Here \(QD-{\cal K}/(2K)=D+V(D)\), \(V'(D)=q\), and \(0\le V(D)\le q_m|D|\). With DBI a positive fixed polarization fraction of a fold, \(\Pi\ge\eta |r-r_c|^{-1/2}\) with \(\eta>0\), would still give logarithmically divergent stiffness energy. Kinetic charge alone has only linear energy growth. The kinetic law comes from Blanchet and Skordis, and the independent polarization and its stiffness come from the repository action. [Blanchet and Skordis, Eqs. 87–90](https://arxiv.org/html/2404.06584v2#S4.SS3.SSS3) · [DBI implementation under the same stiffness](../mixed_dbi_evolution/RESULT.md)

For explicit one-sided data impose zero extrinsic curvature on a spherical leaf without ordinary matter. Write its spatial metric as \(dr^2/f+r^2d\Omega^2\), \(f=1-2Gm/r-\Lambda r^2/3\). Fix \(r_c>0\), \(f_c>0\), and choose the **proper radial component** of polarization \(P=C/r^2\), with \(0<KC/r_c^2<a_0\). This sets \(\Pi=r^{-2}\sqrt f\,\partial_r(r^2P)=0\) identically. On this branch the exact polarization and Hamiltonian constraints reduce to

\[
 \frac{dQ}{dr}=-\frac{QU(P)}{\sqrt f},\qquad
 \frac{dm}{dr}=4\pi r^2 e,\qquad
 e=D+V(D)+W,\qquad \rho_Q=D+P U(P)/Q.
\]

The normal momentum density vanishes on shell. In particular the term proportional to \(P_i n\cdot\partial\ln Q\) cancels against \(\lambda P_i\) in E4, since \(\lambda=-n\cdot\partial\ln Q\) at \(\Pi=0\). The momentum constraint holds for zero extrinsic curvature. The angular or radial stresses determine subsequent metric evolution and impose no additional initial Einstein constraint.

Prescribe the limiting values \(Q_c=1+q_m,\ m_c=m(r_c)\) from the exterior side and introduce \(y=\sqrt{Q_c-Q}\). The radial system becomes

\[
 \frac{dr}{dy}=\frac{2y\sqrt f}{QU},\qquad
 \frac{dm}{dy}=\frac{8\pi r^2\sqrt f}{QU}\,y e.
\]

The limiting value of \(yD\) is \(q_m^{3/2}/(\alpha\sqrt2)>0\), and \(ye\to Q_c q_m^{3/2}/(\alpha\sqrt2)\). All right-hand sides admit smooth one-sided extensions at \(y=0\). The regular ODE therefore has a local exterior solution, with

\[
 r-r_c=\frac{\sqrt{f_c}}{Q_cU_c}y^2+O(y^3),\qquad
 m-m_c=O(y),\qquad
 \rho_Q\asymp e\asymp (r-r_c)^{-1/2}.
\]

Both proper charge and energy integrals converge at \(r_c\); the local curvature sourced by the divergent density can diverge there. Radius, limiting mass, and the nonzero divergence-free flux enter as boundary data. This is a constraint solution on a punctured annulus. It establishes compatibility of DBI with the *density exponent* of a fold. An evolving material map, matching to a regular centre, and a continuation through the singular endpoint would require further equations and boundary information.

## Short-wavelength response of the reduced evolution

Freeze a smooth radial background on scales short compared with variation of its coefficients. Set \(\chi=dD/dh>0,\ u=dU/dP=K/(1-K|P|/a_0)^2>0,\ B=\Gamma F''(\Pi_0)\ge0\). For radial Fourier wavenumber \(k\), \(\delta\Pi=ik\delta P\) and the linearized constitutive equation gives

\[
 (u+B k^2)\delta\Pi=k^2\delta h,\qquad
 \frac{\delta h}{\delta N}=
 \frac{u+B k^2}{\chi u+(1+\chi B)k^2}.
\]

For this frozen-coefficient Newtonian system, keep the clock's self-gravity and hold ordinary matter perturbations zero. Continuity, Euler, and Poisson give

\[
 (\omega-kv_0)^2=N_0 k^2\,\frac{\delta h}{\delta N}-K N_0 .
\]

For \(N_0>0,\ B>0\) the high-\(k\) acoustic speed squared tends to \(N_0B/(1+\chi B)>0\). At \(B=\Gamma,\ \chi=1/\alpha\) this equals \(N_0\) times the coefficient of \(N^2/2\) in the energy bound. For \(B=0\), \(k^2\delta h/\delta N\to u\); there is no increasingly stiff high-frequency restoring force. At \(P=\Pi=0\), \(u=K,\ B=0\), and the formula reduces to \((\omega-kv_0)^2=-K N_0\chi K/(\chi K+k^2)\), with \(\chi K=\mu^2\) for quadratic kinetics. For DBI, \(\chi\) diverges as \(Q\to Q_c\), so even active-branch acoustic support can weaken with compression. These coefficient limits concern each fixed smooth background. Gradients, cosmic expansion and other coupled fields enter the full dynamics and can affect the bounded-frequency terms.

The radial symbol gives acoustic propagation where the stiffness is active. It contains neither a viscosity term nor a \(k^4\) restoring term. It also degenerates at the unpolarized state. It supplies no short-distance dissipative prescription, global smoothness theorem, or unique post-crossing evolution. For comparison the parent theory without the independent stiffness has a wave-number-dependent linear sound speed and zero shear viscosity on FLRW. [Blanchet and Skordis, Eqs. 71 and 74–75](https://arxiv.org/html/2404.06584v2#S4.SS2)
