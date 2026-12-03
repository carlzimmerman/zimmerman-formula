# An explicit cored lens with vanishing active mass at leading order

This construction tests a way of changing shear while preserving the assumed slow-body force. It produces exactly the additive cored profile in [the numerical check](response.md). It has a positive kinetic term and nonnegative second variation against smooth compact matter perturbations on flat space. Its energy grows linearly with radius, the core radius is a free datum and the amplitude is a new coupling. The calculation concerns one placed source. Its centre, abundance, cosmological matching, formation and coupled stability remain open. The cluster transfer fails at the galaxy normalisation.

## What the metric requires

Take \(c=1\), signature \((-+++)\), \(g_{00}=-1-2\Phi,\ g_{ij}=(1-2\Psi)\delta_{ij}\). For a static perturbation of flat space, the linearised Einstein equations give \(G_{00}=2\nabla^2\Psi\), \(R_{00}=\nabla^2\Phi\), hence

\[
\nabla^2\Psi=4\pi G\rho,\qquad
\nabla^2\Phi=4\pi G(\rho+p_r+2p_t).
\]

Null geodesics see \((\Phi+\Psi)/2\) in the usual lensing normalisation, so an added source with zero active density, regular origin and spherical symmetry changes \(\Phi'\) by zero and lenses as effective density \(\rho/2\). A related exterior global-monopole mechanism is described by [Barriola and Vilenkin, PRL 63, 341 (1989), abstract](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.63.341). The core, stability calculation and all applicability conditions here are derived below. Coupling to the adopted clock theory could alter these metric equations.

There is a restriction even before choosing matter. Stress conservation at leading order implies \(p_t=p_r+rp_r'/2\). Vanishing active density then gives

\[
(r^3p_r)'=-r^2\rho,\qquad
p_r=-M(r)/(4\pi r^3),\quad M'=4\pi r^2\rho
\]

for a regular centre. The radial null energy condition gives \(rM'\ge M\), so \(M/r\) cannot decrease. Any positive enclosed mass forces at least linear growth thereafter. A finite-total-mass Plummer profile with \(M\propto r^3/(r^2+b^2)^{3/2}\) violates this condition beyond \(\sqrt2 b\). This restriction uses **separately conserved static spherical stress, globally unchanged time potential, Einstein response and no singular core**. Compensation by another sector, a force-changing transition or modified gravity is outside the argument.

The same obstruction applies to the finite [difference of two cored profiles](response.md). Their positive density difference falls as \(r^{-4}\) beyond a finite baryonic source. Taking the difference of two sigma-model **actions** would give one negative kinetic term. Thus the successful finite projected shape cannot inherit the one-core stability result below by subtraction.

In fact the violation can begin **inside** the lensing range. For the fixed-width example at \(M_b=5\,10^{10}M_\odot\), use \(b=0.25\) Mpc, \(d=1.68\) Mpc. For any compact baryonic source fully enclosed by \(r=d\), the sign at that radius of \(rM'-M\) is the sign of

\[
b F(d/b)-d F(1)< b\pi/2-d(\pi/4-1/2)<0,\qquad F(x)=\arctan x-x/(1+x^2).
\]

Changing only the stress at radii beyond 3 Mpc cannot repair this inequality while keeping this three-dimensional response and vanishing active density inside. The bound applies to the added stress itself. The full stress of several interacting sectors need not have the sign of one increment.

## A constructive matter sector

Use a sigma model with unit internal vector \(n\in S^2\), radial field \(f\), and matter Lagrangian

\[
{\cal L}=-\tfrac12\left[\partial_\mu f\partial^\mu f+
H(f)\partial_\mu n\cdot\partial^\mu n\right].
\]

For \(n=\hat r\), \(f=f(r)\), the angular equation holds because the identity map on the unit sphere is harmonic. The remaining equation and stresses are

\[
(r^2 f')'=H_f,\quad
\rho=f'^2/2+H/r^2,\quad
p_r=f'^2/2-H/r^2,\quad p_t=-f'^2/2.
\]

Choose \(C>0\). Define the single target metric \(df^2+H(f)d\Omega^2\) parametrically for \(0<x<\infty\) by

\[
U=\frac{x^2}{1+x^2},\quad V=1-\frac{\arctan x}{x},
\quad D=U-V,\quad
f(x)=\sqrt C\int_0^x \sqrt{D(t)}\,\frac{dt}{t},\quad
H(f(x))=\frac{C}{2}(U+V).
\]

\(V=x^{-1}\int_0^x U(t)\,dt\) lies strictly below \(U\). Thus \(f\) is increasing and defines a single-valued \(H\). Near zero \(f=\sqrt{2C/3}\,x+O(x^3)\), \(H=f^2+O(f^4)\), with an even analytic expansion of \(H\) in \(f\), giving regular polar coordinates. At infinity \(D\sim\pi/(2x)\), \(f\) tends to a finite endpoint with \(f_\infty-f\propto x^{-1/2}\), and \(H\to C\). It can be extended smoothly by reflection there since \(D\) and \(H\) are analytic in \(1/x\) and \(f_\infty-f\) has an odd local expansion in \(1/\sqrt x\).

Set \(x=r/b\) with **any** \(b>0\). Since \(xV'=D\) and \(r f'=\sqrt{CD}\), the radial equation follows by multiplication by \(r f'\), giving \(C(D+xD'/2)=xH_x\). The stresses are precisely

\[
\rho=C/(r^2+b^2),\qquad p_r=-CV/r^2,\qquad
p_t=-CD/(2r^2).
\]

The active density vanishes identically. The projected effective density is \(\Sigma=\pi C/(2\sqrt{R^2+b^2})\). Its mean inside \(R\) minus its local value is the [tested additive profile](response.md) with \(A=\pi C/2\) in consistent units. The boundary condition at spatial infinity has one angular winding on the sphere of limiting field values. Neither winding nor stress conservation fixes \(C\) or \(b\). In particular the geometric half in the Weyl potential is unrelated to the acceleration coefficient.

## Matter stability in the fixed flat metric

The time kinetic form is the positive target metric and the characteristics are luminal. To check the sign of the static energy Hessian, expand \(\delta f=u(r)Y_{\ell m}\) and the tangent perturbation to \(n\) in the gradient and rotated-gradient harmonics of the unit sphere. Write \(\delta n=v(r)\nabla_\Omega Y_{\ell m}/\sqrt{\lambda}\) for the gradient mode, \(\lambda=\ell(\ell+1)\), with harmonics of unit norm. Modes of distinct degree or order decouple. The energy is

\[
E=\tfrac12\int dr\,d\Omega\,[r^2(f_r^2+H|n_r|^2)+|\nabla_\Omega f|^2+H|\nabla_\Omega n|^2].
\]

Using \(n+\epsilon\delta n-\epsilon^2|\delta n|^2 n/2\) in the angular term gives \(|\nabla_\Omega\delta n|^2-2|\delta n|^2\) with ambient derivatives. Splitting tangent and normal parts gives \(|D_\Omega\delta n|^2-|\delta n|^2\). The rough Laplacian eigenvalue on either vector harmonic is \(\lambda-1\) by commuting a derivative with the scalar Laplacian and using unit-sphere Ricci curvature. The mixed term uses \(\operatorname{div}(\nabla Y/\sqrt\lambda)=-\sqrt\lambda Y\). Hence the second variation for \(\ell\ge1\) is

\[
Q_\ell=\int dr\,\big[r^2u'^2+(\lambda+H_{ff})u^2+
H\{r^2v'^2+(\lambda-2)v^2\}
-2\sqrt\lambda H_f uv\big].
\]

The rotated-gradient sector has only the two nonnegative \(v\)-terms. For \(\ell=0\) use the \(u\)-terms with \(\lambda=0\). Dilation of the exact family gives the positive Jacobi field \(a=r f'\), so integration by parts yields \(Q_0=\int r^2a^2((u/a)')^2dr\).

Translation along a Cartesian direction gives a positive pair \(a=f'\), \(d=\sqrt2/r\) solving the zero-mode equations for \(\ell=1\). Substitution \(u=aU_1,\ v=dV_1\) and integration by parts give

\[
Q_1=\int dr\,\big[r^2a^2 U_1'^2+r^2Hd^2 V_1'^2
+\sqrt2 H_f ad(U_1-V_1)^2\big].
\]

Here \(H_f>0\). For higher modes the added matrix has diagonal \((\lambda-2)(1,H)\) and off-diagonal \(-(\sqrt\lambda-\sqrt2)H_f\). It is nonnegative if \(H_f\le(\sqrt\lambda+\sqrt2)\sqrt H\). In fact \(H_f\le2\sqrt H\). Indeed \(V\ge U/3\) by \(U(t)\ge(t/x)^2 U(x)\) on \([0,x]\), so \(H/C\ge D\). Also

\[
D=x^{-1}\int_0^x t U'(t)\,dt\ge 2U(1-U)/3,\qquad
\frac{H_f}{\sqrt H}=\frac{2U(1-U)+D}{2\sqrt{D H/C}}\le 2 .
\]

These integrations hold first on annuli with compact support. Smooth perturbations through the origin are obtained by cutting off a ball of radius \(\epsilon\) in regular target coordinates. The gradient cost is \(O(\epsilon)\) for bounded smooth perturbations in three dimensions. Thus all compact matter perturbations have nonnegative static second variation. This is a quadratic stability statement for a prescribed background, with no spectral gap asserted. Dynamical metric perturbations, formation from finite-energy initial data, cosmological embedding, nonlinear stability and interactions with the P9 clock are unresolved.
