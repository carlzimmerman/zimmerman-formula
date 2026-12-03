# Strict polarization gradients with two exactly luminal tensor modes

A covariant Maxwell term for the polarization one-form supplies positive gradients for the two transverse polarizations and leaves both gravitational tensor characteristics exactly on the metric cone. The construction keeps \(c_{13}=0\). On the 1,173 frozen galaxy edges, its three polarization-dominated speeds are approximately \(0.21320c,0.30151c,0.30151c\). An analytic quadratic-form bound covers **every wavevector direction** in each cell. A small change to the native switching function extends strict gradient positivity to vacuum and negative divergence. The slow modes couple weakly but nontrivially to minimally coupled matter on a polarized background. A full constrained, variable-coefficient Cauchy theorem and a radiation or formation calculation remain open. [Numerical replay](check.py) · [Values](results.json)

## Covariant action and static backgrounds

Start with the detuned dynamical action \(c_1=c_2=H=10^{-8}\), \(c_3=-c_1\), \(c_4=0\), \(\beta=20\Gamma\). Write \(B_{ab}=2\nabla_{[a}P_{b]}\), where \(P_b=g_{ba}P^a\) and \(P\cdot u=0\) is varied consistently. In the same curvature units in which \(M=8\pi G_b\beta\) multiplies \(|h\nabla_uP|^2\), add \(-\kappa B_{ab}B^{ab}/2\), \(\kappa=jM\), \(j=0.1\). The electric part has positive kinetic energy. Its transverse metric dependence pairs exactly with that of the magnetic curl. A curl without its paired electric part would push a bare luminal tensor outside the metric cone on a transverse polarized background. On static spherical, Killing-aligned backgrounds \(P_bdx^b=P_r(r)dr\) has \(B_{ab}=0\). The new Maxwell action and its first variation vanish there. A nonspherical or moving background can have a genuine Maxwell response. [Convective action and triad](../dynamical/RESULT.md) · [Regulated frame](../../RESULT.md)

For strictly positive compression at all signs of projected divergence, take
\[
 F_\theta(\Pi)=(1-\theta)F(\Pi)+\theta\Pi^2/2,\qquad \theta=10^{-4}.
\]
The archived dimensionless positive switch has \(\int_0^1 F''(q)dq=1\) and \(\int_0^1qF''(q)dq=1/2\) exactly. With vacuum normalization \(F(0)=F'(0)=0\), the native physical function already equals \(\Pi^2/2\) above the join. The modification therefore matches its value and all derivatives on all tested edges. It preserves the zero homogeneous background contributions at \(\Pi=0\). Its curvature at zero and on the previously inactive negative side is now \(\theta\), and its perturbation equations and negative-divergence constitutive response change. If only positive active backgrounds matter, the Maxwell construction there works with the original unmodified \(F\). For this completed action \(g=\Gamma F_\theta''/\beta\) lies between \(5\times10^{-6}\) and 0.682, with \(g=0.05\) on every numerical edge. [Archive switch and bounds](../RESULT.md) · [Exact input moments](results.json)

## The two shift constraints

Use the local rest frame and symmetric spatial triad of the convective calculation. Take the wavevector along \(z\), write transverse projections with a subscript \(T\), and set \(Q=\sqrt M\,\delta P_{\rm triad}\), \(U=\sqrt M\,p\). The independent frame tilt \(v\) is transverse in the chosen gauge. Let \(t=N_T'\), \(w=\nabla\cdot N_L\), \(\zeta\) be the metric curvature perturbation, and \(h\) its transverse-traceless two-tensor. A prime denotes the derivative along \(z\). In units \(|k|=1\), use a real principal covector with time/spatial ratio \(\lambda\); the opposite Fourier sign reverses the corresponding shift eigenvectors. The lapse remains the bare constraint \(n'=-2\zeta'/H\). The lower-derivative potential, \(P\cdot a\) and the first variation of the native switch do not enter this two-derivative principal symbol.

With \(A=6+4/c_2\), \(D=4/H-2\), \(w_0=(3+2/c_2)\lambda\zeta\), and \(\mathcal Lt=(U_z t-\hat z\,U_T\cdot t)/2\), the unreduced real form after the lapse, before both shifts, is
\[
\begin{split}
 &(A\lambda^2-D)\zeta^2+(H\lambda^2-c_1)|v|^2
 +(\lambda^2-1)|h|^2/4
 -c_2(w-w_0)^2+|t|^2/2
 +|\lambda Q+\mathcal Lt|^2-g(Q_z+2U_z\zeta)^2\\
 &+j(\lambda^2-1)|Q_T+\zeta U_T+hU_T/2|^2\\
 &+j\left[\lambda(Q_z+U_z\zeta)-U_T\cdot(t-v)-U_z w\right]^2 .
\end{split}
\]
Indeed \(\sqrt M\,\delta P_i=Q_i+\zeta U_i+h_{ij}U_j/2\), and \(\sqrt M\,\delta P_0=U\cdot(N-v)\). Both electric and magnetic derivatives now come directly from the exterior derivative of this same covector. The longitudinal electric square is essential; deleting it would give the wrong shift, vector and scalar equations. For fixed physical fields the form is strictly convex in \(t\), strictly concave in \(w\) whenever \(j U_z^2<c_2\), and has a unique saddle. Either order of extremization gives the same reduced form.

## Every direction on the tested cells

At \(|\lambda|\ge1\) both Maxwell terms are nonnegative before imposing the constraints. Choose \(w=w_0\) as a trial value for the maximum and then minimize over \(t\). The convective kinetic term after minimization is bounded below by \(\lambda^2 |Q|^2/(1+|U|^2/2)\), since \(\|\mathcal L\|\le |U|/2\). Also
\[
 g(Q_z+2U_z\zeta)^2\le1.25g|Q|^2+20g|U|^2\zeta^2.
\]
Here \(A-D=8\). Thus the reduced symbol is positive definite for \(|\lambda|>1\) and positive semidefinite at \(|\lambda|=1\) whenever \(1/(1+|U|^2/2)>1.25g\) and \(8>20g|U|^2\). The physical kinetic matrix is positive by the same bound at large \(|\lambda|\). For an arbitrary pure TT perturbation at \(\lambda^2=1\), \(Q=v=\zeta=t=w=0\) satisfies all the principal field equations; the Maxwell transverse expression and its variations vanish, and the longitudinal expression contains no TT variation. Both metric tensor modes remain luminal **exactly**. No multimessenger tolerance or cancellation at a chosen angle is required. For context, the observed GW170817/GRB 170817A speed-difference interval was \([-3\times10^{-15},+7\times10^{-16}]c\) under the collaboration's emission-delay assumptions. This local characteristic calculation does not model the source or propagation path of that event. [LIGO–Virgo, Fermi and INTEGRAL](https://arxiv.org/abs/1710.05834)

At \(\lambda=0\), set \(t=0\) as a trial value for the minimum and maximize over \(w\). The most the positive longitudinal electric term can add is
\[
 j_{\rm eff}|U_T\cdot v|^2,\qquad
 j_{\rm eff}=j/(1-jU_z^2/c_2).
\]
The remaining terms are bounded above by
\[
 -D\zeta^2-(c_1-j_{\rm eff}|U|^2)|v|^2-|h|^2/4
 -g(Q_z+2U_z\zeta)^2-j|Q_T+\zeta U_T+hU_T/2|^2.
\]
This is negative definite whenever \(c_1>j_{\rm eff}|U|^2\), \(g>0\), \(j>0\). All three independent polarization gradients now have restoring energy. The reduced form is a real symmetric pencil \(K\lambda^2+C\lambda-S\) with \(K,S>0\). Its companion linearization has a positive energy symmetrizer \(\mathrm{diag}(S,K)\). It therefore has real, semisimple, nonzero speeds, uniformly in direction on the compact unit sphere, and the time-cone bound puts all their magnitudes at most one. This is a frozen physical Fourier evolution estimate. The shift elimination is a constraint reduction; a local finite-propagation theorem for all gauge-invariant observables or nonlinear metric evolution would require additional analysis.

Across the 1,173 uncapped cells, \(|U|^2=Mp^2\) ranges from \(3.964\times10^{-21}\) to \(3.3511\times10^{-18}\). Both \(j|U|^2/c_2\) and \(j_{\rm eff}|U|^2/c_1\) are at most \(3.352\times10^{-11}\). The resulting inequalities have large margins, also allowing the quoted range of transition curvatures at these polarizations. In addition to the all-angle proof, direct elimination of the three shifts followed by an unrestricted 16-root companion calculation was checked at 323 angles and magnitudes and 24 vacuum/transition controls. At active density the smallest sampled positive speed is 0.2132007. The unrestricted numerical maximum exceeds one by \(7\times10^{-16}\) of rounding; the analytic bound fixes it to one. The even scalar's two independent matter fronts are those of the existing prescribed-frame wave principal symbol. At \(p=0\) the additional vacuum modes have speeds \(\sqrt{j/(1+j)}=0.3015113\) twice and \(\sqrt{\theta/[20(1+j)]}=0.0021320\). These are positive-speed vacuum polarizations even though the original unswitched vacuum divergence had zero second derivative. [Frozen edge definitions](../RESULT.md) · [Parameter and matrix checks](results.json) · [Even wave symbol](../../../AUDIT.md)

## A polarization that couples to an ordinary source

Put \(U\) in the \(xz\) plane. The odd sector consists of \(Q_y,h_{xy},N_y\), together with a decoupled bare frame tilt. Eliminate the transverse shift in its convective square, then impose the TT equation at \(\lambda^2\ne1\). One obtains the exact oblique branch
\[
 \omega^2=\frac{j}{1+j+j|U|^2/2}
 \left(|\boldsymbol k|^2+(U\cdot\boldsymbol k)^2/2\right),
\quad
 \frac{h_{xy}}{Q_y}=-\frac{jU_T}{1+jU_T^2/2},\quad
 \frac{N_y}{Q_y}=-\frac{\lambda U_z}{1+U_z^2/2}.
\]
Here \(U_T\) denotes the transverse \(x\) component. The dispersion is an ellipsoidal, constant-coefficient local wave cone with maximal speed below light. The direct replay inserts the analytic eigenvector into the full oblique matrix. Minimal matter has the linear coupling \(h_{xy}T^{xy}+N_yT^{0y}\), up to the common normalization and Fourier convention. At \(k\parallel p\), the shift per unit \(Q_y\) has magnitude \(1.90\times10^{-11}\) to \(5.52\times10^{-10}\) on the edge cells. At \(k\perp p\) the spatial shear term survives. Conserved stress can have nonzero overlap in either case. At \(p=0\) the principal overlap vanishes, while lower-derivative mixing is a finite-frequency question. The numerical amplitudes above use the displayed curvature normalization and do not constitute an energy-loss rate.

The construction establishes strict gradient energies and causal characteristic speeds on the specified frozen backgrounds. It changes the response on negative divergence, introduces a slow vacuum compression, and can change finite-frequency forces in matter. Arbitrary independent polarization amplitudes in an evolving solution need not obey the cell bound. Cosmological perturbations, a retarded signal on a Galactic geometry, source radiation including the relevant wavelengths, and the initial-value formulation of the full covariant system remain to be calculated.

Run `python3 -B check.py` here to reproduce the numerical output.
