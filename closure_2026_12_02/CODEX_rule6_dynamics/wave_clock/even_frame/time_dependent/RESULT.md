# Can several frequencies supply the missing wave charge?

For the classical orientation-even action, positive-frequency interference still fails the isolated halo charge test. Assume a static spherical metric, the frame aligned with its Killing vector, an asymptotically decaying mean intensity, and a Killing spectrum in \(0\le\Omega\le1\) in units of the vacuum mass. With a local spectral-power mean frequency of at least 0.5 on the inner test shell, the nonlinear action excludes **all 191 canonical and 196 alternate** present-day targets at \(m=10^{-20}\) eV. The requirement can be weakened to just 0.1% of the nominal outer-shell charge. The proof covers coherent beat nodes and ensemble averages of solutions on the same static geometry. It does not presume that a sum of solutions solves the nonlinear equations.

The same field has a real dynamical alternative. A radial oscillation generates a negative-frequency component and a component above the vacuum continuum while conserving positive charge. On a contracting finite-volume spacetime the full action can transport the required charge into a fixed 74.55 kpc ball in finite time. In an inhomogeneous, self-gravitating launch the initial inward current and the first generated polarization can also be computed from the actual field equations. None of these constructions selects a third fold. [Infall data and finite-time solution](INFALL.md) · [Numerical results](results.json)

## An exact time-averaged field equation

Fix \(ds^2=-N^2dt^2+B^2dr^2+r^2d\Omega_2^2\), \(u=N^{-1}\partial_t\), \(p=Nr^2/B\), \(h=NBr^2\). Write \(Y=|\Psi|^2\), \(U=\langle Y\rangle\) for the long-time or stationary ensemble average, and \(q(Y)=\sqrt{2V'(Y)}\). Assume that the local time boundary terms vanish under averaging, spatial derivatives commute with that average, and the indicated first-derivative moments exist. For a polar lift \(\Psi=\sqrt Y e^{-im\tau}\), let \(T=\partial_t\tau/N\), \(v=\partial_r\tau/B\), \(z=(T^2-v^2)/q^2\), \(s=v^2/q^2\), \(e=Yq'/q\), and \(t_s=Y_s/Y\). Define \(F(z-1)=\sqrt{1+(z-1)^2}-1\), \(R=F(z-1)-\epsilon g(z)l(s)\). A prime below differentiates in areal radius unless otherwise specified. [Exact action](../RESULT.md) · [Coefficient and node extensions](../AUDIT.md)

The Cartesian field equation contracted with the two real wave components gives

\[
\frac{(p U'/2)'}h=
\left\langle\frac{|\partial_r\Psi|^2}{B^2}-
\frac{|\partial_t\Psi|^2}{N^2}+m^2 q^2Y-m^2\mathcal C\right\rangle,\qquad
\mathcal C=\alpha Yq^2[(1+t_s+2e)R-2e(zR_z+sR_s)].
\]

One derivation starts in polar variables with \(\square\sqrt Y/m^2+2\sqrt Y L_Y|_{\partial\tau}=0\). Applying the product rule to \(Y/2\) recombines the canonical amplitude and phase terms into \(|\partial\Psi|^2\). In Cartesian variables the derivative correction depends on first derivatives through \(\operatorname{Im}(\Psi^*\partial\Psi)\), so contracting its first-derivative momentum with \(\Psi\) vanishes. Its remaining amplitude variation gives exactly \(\mathcal C\). Thus the identity extends through wave zeros. This step retains the correlations of nonlinear quantities before averaging.

At each radius with \(U>0\) take normalized spectral-power moments \(S_1=\langle\Omega\rangle_\omega\), \(S_2=\langle\Omega^2\rangle_\omega\), \(V_1=\langle(1-\Omega)^2\rangle_\omega\), for modes \(e^{-im\Omega t}\). The same formulas apply to a continuous power spectrum by Parseval. Demodulation gives

\[
  \langle Y(T-1/N)^2\rangle\le
  \langle|\partial_t(e^{imt}\Psi)|^2\rangle/(N^2m^2)=UV_1/N^2.
\]

Use \(F(x^2-1)\le3(|x|-1)^2\). After rationalizing \(F\), this follows from \((|x|+1)^2\le3\max(2,x^2)\) and \(1+\sqrt{1+(x^2-1)^2}\ge\max(2,x^2)\). The 1-Lipschitz bound on \(F\) then gives \(q^2R\le3(|T|-q)^2+v^2\), uniformly at arbitrarily deep destructive interference. Let

\[
 e_m=0.00018,\quad A=.05(1+2e_m),\quad H=6A,\quad E=.10e_m(1+16\epsilon),\quad
 \delta=\max(q_s-1,1/N_0-1).
\]

Here \(q_s=1+1/\sqrt{\lambda_D}\) and \(N_0=\sqrt{1-(1000\,{\rm km/s}/c)^2}\). Assume \(N_0\le N\le1\) on the exterior from \(.8R_3\) to infinity. Use \(\alpha(1+t_s)\le.05\), \(e<e_m\), \(|R_z|\le1+16\epsilon\), \(|R_s|\le\epsilon\). The spatial-gradient cost in \(\mathcal C\) is bounded by \((A+E+.10e_m\epsilon)|\partial_r\Psi|^2/(m^2 B^2)\), with coefficient below 0.051. The temporal costs are bounded by \(U[(E S_2+H V_1)/N^2+H\delta^2]\), using \((|T|-q)^2\le2(T-1/N)^2+2\delta^2\). Consequently

\[
\frac{(p U'/2)'}{m^2hU}\ge
\frac{\langle q^2Y\rangle}{U}
-\frac{(1+E)S_2+HV_1}{N^2}-H\delta^2 .
\]

This gives a spectral test outside the positive band as well. At \(U\ge kY_{\rm cos}\), monotonicity of \(q(Y)\) gives \(\langle q^2Y\rangle/U\ge1+(q_{\rm cos}^2-1)(1-1/k)\): the part of the mean intensity from \(Y<Y_{\rm cos}\) is at most \(Y_{\rm cos}\). For \(0\le\Omega\le1\), \(V_1\le1-S_2\), so \((1+E)S_2+H V_1\le1+E\). The lower bound \((pU')'\ge2m^2 h d_k U\) has

\[
d_k=1+(q_{\rm cos}^2-1)(1-1/k)-(1+E)/N_0^2-H\delta^2>0
\]

for both \(k=2\) and \(k=1.25\). At \(k=2\), \(d_k=0.0001464704/0.0001463996\) on the two footings. For general spectra a necessary condition **to erase this guaranteed positive curvature at a point** is \((1+E)(S_2-1)+HV_1\ge N_0^2d_k\), about \(1.46\times10^{-4}\). Crossing this diagnostic only removes that lower bound. Different spectra on either side of a radius, radiating boundary data, an evolving metric, or a tilted frame require their own equations.

## From intensity to the physical charge

The Noether charge in the static frame is \(I=YT(1+\alpha R_z)\). It can change sign during interference. By Cauchy–Schwarz and Parseval,

\[
\left|\frac{N\langle I\rangle}U-S_1\right|
\le .05(1+16\epsilon)\sqrt{S_2}.
\]

Thus on the positive band \(\langle I\rangle\le (1+.05008)U/N\). Requiring \(S_1\ge1/2\) on the inner shell gives the lower bound \((.5-.05008)U/N\) there. One further budget premise is needed for a signed averaged current. The inner-shell **positive charge is individually bounded** by the allowed galactic stock. This follows from the cumulative positive Rule 6 assignment, or from a net-ball bound if the mean charge of the rest of the ball is nonnegative. An arbitrarily large compensating negative charge elsewhere would invalidate the net-ball inference.

Take the previously tested shells \([.95R,R]\), \([.80R,.85R]\), \(R=R_3\), \(.99\le B\le1.01\) there and through their intervening gap. Denote their Euclidean shell volumes by \(V_o,V_i\). A required mean mass-equivalent charge \(M_o\) gives at some point \(r_c\) on the outer shell

\[
U(r_c)/Y_{\rm cos}\ge
\frac{M_o}{\rho_{\rm cos}(1.01)V_o}\frac{N_0 q_{\rm cos}}{1+.05008}.
\]

If this exceeds \(k\), its connected high-intensity interval reaches \(.80R\) and decreases outward, by the curvature inequality and decay at infinity. In the inward coordinate with \(d\xi=-dr/p\), ordinary hyperbolic-cosine comparison gives \(U(r)\ge U(r_c)\cosh L\) on the inner shell, \(L=m\sqrt{2d_k}(.99) N_0(.80)^2(.10)R\). Taking \(r_c\) to have at least the mean outer charge density yields

\[
\frac{M_i}{M_o}\ge
\frac{.5-.05008}{1+.05008}\frac{.99}{1.01}N_0\frac{V_i}{V_o}\cosh L .
\]

Only the requested shell amount and total allowance come from the layout. No radial shape is assigned to the wave. [Native shell comparison and boundary conventions](../standing_wave/RESULT.md) · [TFD cell inventory](../../../../../closure_2026_11_29/TFD1_third_caustic_dynamics/evolution/run/values.json)

| Native footing | Exclusions | Minimum \(\log_{10}(M_i/C_*)\) at full outer charge, \(k=2\) | At 0.1% outer charge, \(k=1.25\) | Largest necessary mass ceiling, full outer charge |
|---|---:|---:|---:|---:|
| Canonical | 191/191 | 2,439.79 | 1,288.24 | \(8.680\times10^{-24}\) eV |
| Alternate | 196/196 | 2,439.17 | 1,287.78 | \(8.684\times10^{-24}\) eV |

The intensities of all positive-band mixtures obey the differential constraint even if \(S_1<1/2\). Their net charges would then require a new argument. Assigning independent stresses and phases to separate classical fields, or replacing this nonlinear Lagrangian by its value at a mean density, changes the problem. Multistate models that add independent stress tensors have a different closure. [Bernal et al., semiclassical construction and effective fields](https://doi.org/10.1103/PhysRevD.81.044031)

## A physical single-field source of additional frequencies

At fixed homogeneous positive charge on a prescribed Minkowski metric, \(f=f_0\) and proper frequency \(q\) give an exact circular solution. Near it the fixed-charge radial oscillator has

\[
\nu/m=2q\sqrt{(1-2\alpha e)(1+e)/(1+2\alpha)},\qquad
h_q=\sqrt{(1-2\alpha e)/[(1+2\alpha)(1+e)]}.
\]

Indeed \(I_Q=Y(1+2\alpha)\), \(I_Y=q(1-2\alpha e)\). Eliminating the phase velocity at fixed charge gives the radial stiffness \(V''(1-2\alpha e)+I_Y^2/I_Q\). A relative radial displacement \(\eta\cos\nu t\) gives sidebands \(q\mp\nu/m\) of relative amplitudes \(\eta(1\pm h_q)/2\) at first order. The exact fixed-charge potential has a strict local minimum and the nearby radial trajectories are periodic. The phase accumulates its independent mean advance each period.

At the canonical cosmic density these signed frequencies are **−0.907836 and 2.908187**. Direct nonlinear evolution at \(\eta=10^{-4}\) gives amplitudes \(0.976878\eta\) and \(0.023080\eta\), with a physical charge-inversion residual below \(2.3\times10^{-16}\). A second field is unnecessary. This finite-density solution on a prescribed metric has no vacuum exterior. Its new frequencies demonstrate an escape from the spectral premise; they do not demonstrate a localized galaxy, an outgoing radiation lifetime, or successful folding. Four independent two-mode interference checks per footing test the integrand close to nodes. Those trial Fourier jets serve as algebraic controls. [Fixed-charge homogeneous equations](../../cosmology/even/RESULT.md) · [Replay script](check.py)

Run `python3 -B check.py` from this directory. The saved result reproduced byte for byte on a second run. The finite Fourier quadrature controls retain ten significant digits after their full-precision assertions. [Verified run and input hashes](manifest.json)
