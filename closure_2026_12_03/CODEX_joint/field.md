# A variational field for the extended lensing signal

Checkpoint joint-1. This construction works at Newtonian order on regular annuli. It replaces an imposed *extra* halo with a gravity response that is sourced by baryons. It is an inverse construction using the lensing profile found after inspecting the data. Its action encodes the desired shape. The gain is an equation for extended sources and a verifiable stability condition for perturbations of the field.

## Field and source

Write \(K=4\pi G\). The ordinary weak potential \(U\) obeys \(\Delta U=K(\rho_b+\rho_d)\), where \(\rho_d\) is the cold density. A new scalar \(\chi\) gives the baryon potential \(U+\chi\) and the cold potential \(U\). This split implements the source \(\rho_b\) by reciprocity. Assign *both* physical metric potentials for ordinary matter and light the value \(U+\chi\), so that the Weyl potential is \(U+\chi\). This last equality is a weak-field prescription. Its extension to a common relativistic action remains open. A scalar multiplying the whole metric by a conformal factor would leave null trajectories unchanged.

For \(s=|\nabla\chi|>0\) put \(n=\nabla\chi/s\), \(h=\nabla\cdot n/2\), \(\mathcal P=I-n n^T\), and \(S=\mathcal P (\nabla n)\mathcal P-h\mathcal P\). The last tensor is the trace-free curvature of a level surface. On an increasing radial background \(h=1/r\) and \(S=0\). In the sector \(h>0\) use the static functional
\[
E_\chi=\frac1K\int \big[F(s,h)+\xi(s,h)|S|^2+K\rho_b\chi\big]d^3x .
\]
This uses local spatial derivatives and no specified halo center. It is invariant under spatial rotations and translations. On a regular spherical solution, variation gives
\[
(r^2 F_s)'=K r^2\rho_b,\qquad F_s=B=\frac{G M_b(<r)}{r^2}
\]
with the inner flux fixed by the enclosed baryons. Radial variation of \(h\) and \(S\) vanishes. Rotational invariance makes radial stationarity sufficient against all compact first variations, since averaging a variation over rotations preserves its first variation.

For a trial \(B>0\), set \(r=1/h\), \(m=B/(Gh^2)\), \(b=b_0(m/M_0)^p\) and outer scale \(c_o>b\). Use \(c_o=k b\) or \(c_o=b+D\). Define
\[
T(B,h)=\frac{\sqrt{Gm a_0}}{r^2}
  \left[c_o\arctan(r/c_o)-b\arctan(r/b)\right].
\]
Let \(B(s,h)\) be the inverse in the first argument, and \(F(s,h)=\int_0^s B(v,h)dv\). Then the field gives **\(\chi'=T(GM_b(<r)/r^2,1/r)\)**. In particular the baryonic mass in an extended cluster is evaluated at every radius. Replacing it by a single aperture mass changes the field being tested.

### Invertibility

For a point mass \(m\), the integral giving \(r^2 T/\sqrt{Gm a_0}\) is
\[
\int_0^r u^2\left[\frac1{u^2+b^2}-\frac1{u^2+c_o^2}\right]du .
\]
The derivative of \(\log[\sqrt m(c_o^2-b^2)/((u^2+b^2)(u^2+c_o^2))]\) with respect to \(\log m\) is at least \(1/2-2p\) for \(c_o=kb,\ k>1,\ p\ge0\). For \(c_o=b+D,\ D>0\), put \(v=b/(b+D)\). The lower bound is \(1/2-p[2+2v-2v/(1+v)]\ge1/2-3p\), with strict improvement for finite \(b/D\) when \(p>0\). Thus \(T_B>0\) for \(0\le p<1/4\) in the first family, and \(0\le p\le1/6\) in the second. At equality in the second family the force can have a finite supremum at fixed \(h\). The inverse is used on the open image of \(T\). For larger \(p\) the displayed bound can be tested on a finite mass range. In all these increasing regimes \(F_{ss}=1/T_B>0\).

## What produces the shear

For a compact baryonic source outside its support, the equivalent additional density, its total mass and projected excess surface density are
\[
\begin{aligned}
\rho_{\rm eff}(r)&=\frac{\sqrt{Gm a_0}}{4\pi G}
 \left[\frac1{r^2+b^2}-\frac1{r^2+c_o^2}\right],\\
M_{\rm eff}(\infty)&=\frac{\pi\sqrt{Gm a_0}}{2G}(c_o-b),\\
\Delta\Sigma_\chi(R)&=\frac{\sqrt{Gm a_0}}{4G}
 \big[J_b(R)-J_{c_o}(R)\big],\\
J_t(R)&=\frac{R^2}{\sqrt{R^2+t^2}\,(\sqrt{R^2+t^2}+t)^2}.
\end{aligned}
\]
The exterior acceleration fixes the entire cylindrical mass inside any exterior projected radius, including the contribution from the source interior. These expressions follow from \(M_{\rm eff}(<r)=r^2T/G\) and the line integral of \(1/(r^2+t^2)\). The equivalent density represents the field's contribution to gravity. Interpreting it as additional material charge would break the host budget. For an extended source, differentiation of \(r^2 T/G\) includes a term proportional to \(M_b'(<r)\). The fixed-mass expression for \(\rho_{\rm eff}\) alone omits that term.

For a point or extended positive spherical source, \(0<T/g_{\rm law}\le r^2/(3b^2)\) because \(g_{\rm law}\ge\sqrt{Gm a_0}/r\) and the integrand above is at most \(u^2/b^2\). Thus a field appreciable in outer lensing can be weak in the disk. Evolving the host in this field also changes its mass, which the bound on the *direct* force cannot control.

## Angular stability at fixed source

Take a smooth radial solution on a compact annulus where \(s,h,F_{ss}>0\), with a nonnegative nonincreasing spherical source or vacuum. Assume \(K r\rho_b\le 3B\), as follows from the enclosed mean for a globally nonincreasing source. Use smooth compact variations \(f(r)Y_{\ell m}\) with real harmonics of unit square integral. Write \(L=\ell(\ell+1)\). Then
\[
K\delta^2E_\chi=\int\!\left[A(f')^2+L\{M+(L-2)H\}f^2\right]dr,
\quad A=r^2 F_{ss},\quad M=\frac{2F_s+(F_{sh})'}{2s},\quad
H=\frac{h^2}{s^2}\left(\xi+\frac{F_{hh}}4\right).
\]
Here prime differentiates the full background. To verify, \(\delta s=f'Y\), \(\delta h=-LfY/(2sr^2)\), and the angular integrals of \(\delta^2s,\delta^2h,|\delta S|^2\) are respectively
\[
\frac{Lf^2}{sr^2},\qquad -\frac{L}{2r^2}(f^2/s^2)',\qquad
\frac{L(L-2)f^2}{2s^2r^4}.
\]
The last factor follows by integrating the squared trace-free Hessian of \(Y\) on the unit sphere. Integrating the mixed term and the \(F_h\) term by parts gives the stated coefficients.

Spherical stationarity gives \(As'=Kr^2\rho_b-2rF_s+F_{sh}\), hence \((As')'=Kr^2\rho_b'+2sM\). The monopole is nonnegative. The dipole quadratic form is
\[
Q_1=\int\!\left[As^2((f/s)')^2 - Kr^2\rho_b' f^2/s\right]dr\ge0 .
\]
For \(\ell\ge2\), \(Q_\ell-Q_1=\int(L-2)(M+LH)f^2dr\). Positivity follows from \(H\ge \max(0,-M/6)\). The prescription can be universal. Define
\[
N_j(s,h)=\frac{2B+F_{ssh}[h^2 F_{sh}+(j-2)h B]/F_{ss}-h^2F_{shh}}{2s}
\quad (j=0,3).
\]
On the backgrounds in question \(M\) lies between these two endpoints because \(j=K\rho_b/(hB)\) lies between 0 and 3. Choose
\[
H=\frac{\sqrt{N_0(s,h)^2+N_3(s,h)^2+(B/s)^2}}6,\qquad
\xi=\frac{s^2 H}{h^2}-\frac{F_{hh}}4.
\]
This yields a positive margin in the high harmonics at every regular point. Orthogonality permits summation over harmonics. The radial field is unaffected by \(\xi\). This choice deliberately stabilizes the static response. Its off-sphere dynamics and magnitude have no independent calibration.

## Time evolution and limits

One explicit dissipative dynamics for a **fixed** source uses the positive gradient metric
\[
 \tau\int F_{ss}\nabla\dot\chi\cdot\nabla v\,d^3x=-K\,\delta E_\chi[v],\qquad \tau>0 .
\]
Fix the additive potential at the outer boundary and impose the enclosed flux at the inner boundary by the associated boundary work. Equivalently in the radial sector subtract \(B_{\rm source}(r)s\) from the radial energy density. Testing with \(\dot\chi\) gives nonincreasing energy. The radial equation integrates exactly to
\[
 B(s(t),1/r)=B_{\rm source}(r)+
 [B(s(0),1/r)-B_{\rm source}(r)]e^{-t/\tau}.
\]
An arbitrarily small positive seed on a regular annulus approaches a unique extra field for the imposed source. The energy source term and flux boundary work enter this statement. This is an effective relaxation law with a free time scale and no derived heat sink. It establishes conditional relaxation of an induced field, distinct from delivery of conserved material. The collapse experiment uses its instantaneous equilibrium limit.

Three limits matter. At \(s=0\) the normal is undefined, and at \(h=0\) the curvature prescription is singular. The homogeneous cosmological state therefore requires additional physics. Adding only an ordinary positive \(\dot\chi^2\) term gives high-angular-frequency modes with \(\omega^2\) growing as the fourth power of tangential wavenumber due to \(H>0\). This fails a light-cone bound at sufficiently short wavelengths. Finally the material clock and the metric are external to the positivity proof. The result is **static field stability on regular spherical backgrounds**, with no guarantee for collapse, a relativistic vacuum or the full coupled system. Every positive \(a_0\) has the same monotonicity and stability argument. It leaves \(\kappa\) free.

