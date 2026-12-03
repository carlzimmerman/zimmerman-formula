# What the curvature-dependent clock propagates

The proposed multiplicative switch loses positive charge susceptibility at a finite curvature. Its approach also includes a short-wavelength scalar gradient instability. The convex alternative avoids these failures on the tested closed turnaround patch. Its ordinary-matter response differs from D0 over a 400 Myr linear evolution. The response depends on the initial matter and charge perturbations. A small local response mass alone does not establish suppression of nonlinear galactic capture. [Coupled finite-time results](TRANSFER.md)

## Eliminate the charge at the curvature of the perturbed leaf

Use \(c=1,\ K=4\pi G\), \(R={}^{(3)}R\), and energy potential \(E(I,R)\). The clock terms in the Lagrangian are \([IQ-E]/(2K)\). On a regular branch \(Q=E_I\). Write

\[
 A=E_{II},\quad B=E_{IR},\quad C_R=E_{RR},\quad
 S_c=C_R-B^2/A,\quad T=1-2E_R,\quad G=T+2QB/A.
\]

For \(L(Q,R)=IQ-E\), \(L_{QQ}=1/A,\ L_{QR}=-B/A,\ L_{RR}=-S_c\). Dropping the last term in \(S_c\) can substantially overestimate the scalar restoring force. About homogeneous zero polarization, the original \(P\cdot a-W\) gives \(+a_i a^i/(2K)\) on eliminating \(P\), and the adopted blend contributes zero at quadratic order. The remaining ADM action multiplied by \(4K\) is \(K_{ij}K^{ij}-\theta^2+R-2\Lambda+2L+2a_i a^i\), with optional added \((T-1)\sigma_{ij}\sigma^{ij}\). All curvature operators here are spatial with respect to the clock. They are extensions of the adopted action. [Source polarization equations](../../../../qwen_claude_field_theory/papers_2026/PAPER70_field_equations_closure_2026.tex) · [D0 kinetic branch](../../family_clock/DBI_FAMILY.md)

For the first proposal \(E=E_0+I^2 S(u)/(4m_T^2)\), \(u=R/D,\ D=2\Lambda+dI,\ d=2(1+1/X),\ X=5.41,\ m_T=20/{\rm Mpc}\), \(S=u^4/(1+u^4)\). At \(u=1\) its contribution to \(4m_T^2 A\) is \(1-4x+x^2,\ x=dI/D\). It is negative near the specified turnaround. At the canonical reference charge \(149.85I_0\) a fixed-charge curvature scan has \(A=0\) at \(u=0.704884\), then \(A=-0.00123245\ {\rm Mpc}^2\) at the closed turning point \(u=1.0001461\). Already at \(u=0.70\), \(A=1.197\times10^{-5}\ {\rm Mpc}^2>0\) while \(S_c=-5.784\times10^{-4}\ {\rm Mpc}^2\), giving a negative squared high-frequency scalar speed on an expanding or closed background. This scan is a local constitutive test. [Calculation](check.py) · [Inputs and output](run/results.json)

## Two convex alternatives and their limits

Set \(E=E_0+C D F(R/D)\), with \(C=1/\lambda_D,\ F(u)=(1+u^4)^{1/4}-1\). Consider both the affine \(D\) above and the concave \(D=2\Lambda+d I_* I/(I_*+I)\), \(I_*=m_T^2/\lambda_D\). Write \(A_0=E_0''\) and \(A_\parallel=A_0+CD''(F-uF')\). Then

\[
 E_R=CF',\quad C_R=CF''/D,\quad B=-D'uC_R,\quad
 A=A_\parallel+(D'u)^2C_R,\quad S_c=C_R A_\parallel/A .
\]

For both denominators \(A_\parallel>0\) at positive charge, since \(F-uF'\le0\) and \(D''\le0\). Thus \(A>0\) and \(S_c\ge0\). A one-sided \(F_+=0\) at \(u\le0\), \(F_+=F\) at \(u>0\), is \(C^3\). At flat FLRW its background and quadratic action exactly equal those of D0; on open homogeneous slices the modification is identically zero. For the two-sided function, flat FLRW is also unchanged through quadratic order.

On a homogeneous isotropic slice define \(\kappa_s=R/6\), physical wavenumber \(k\), and \(H=\dot a/a\). Tensor kinetic and gradient coefficients relative to Einstein gravity are respectively \(T_\sigma\) and \(T\), with \(T_\sigma=1\) for the uncompensated action and \(T_\sigma=T\) when the shear term is included. Linear transverse-traceless perturbations have \(\delta R=0\), hence \(c_T^2=T/T_\sigma\). This is a local propagation result; arrival-time comparisons require an actual propagation path.

The scalar harmonic shift \(b\) enters the kinetic block through \(-6Z^2-4Zb-D_b b^2\), with \(Z=\dot\zeta-H\alpha,\ \alpha=\delta N/N\) and

\[
 D_b=\frac{2(1-T_\sigma)}{3}+\frac{2\kappa_s T_\sigma}{k^2},\qquad
 G_b=4/D_b-6.
\]

The curvature term in \(D_b\) follows by integrating the squared spatial Hessian of the scalar shift on the constant-curvature leaf. Eliminating the shift gives \(G_b Z^2\) in the source-free block. The polarization and clock then give \((2k^2+Q^2/A)\alpha^2\). The leading curvature restoring term is \( -16S_c k^4\zeta^2\). The finite-time derivation retains the ordinary-dust mode explicitly. For closed \(\ell\ge2\), \(k^2=\ell(\ell+2)\kappa_s\), so \(G_b>0\) in both positive-curvature variants and the two dynamical kinetic coefficients are positive. [Full scalar action and constraints](TRANSFER.md)

* Without the shear term the propagating high-\(k\) scalar obeys \(\omega^2/k^2\to8(\kappa_s+H^2)S_c\); the independent pressureless matter mode has zero leading acoustic speed. This follows from the leading kinetic form \(2k^2[(\dot\zeta-H\dot\pi)^2/\kappa_s+\dot\pi^2]\), where \(\pi\) is the ordinary-dust proper-time perturbation. At turnaround this simplifies to \(8\kappa_s S_c\). For affine \(D\), a homogeneous matter-only patch with the stated baryon ratio has \((\kappa_s+H^2)/D\le[1+q_m+2CF(u)]/6,\ q_m=\lambda_D^{-1/2}\). The functions \(F''\) and \(FF''\) each obey \(0\le F'',FF''\le3\) for \(u\ge0\), giving \(c_s^2\le4C(1+q_m+2C)\ll1\). It is essential here that the denominator keeps growing with charge.
* In the concave case the denominator saturates. At \(u=1\) and increasingly large \(I\), \(S_c\) tends to the positive \(CF''(1)/D_\infty\) while \(\kappa_s+H^2\) increases without bound. A canonical homogeneous expanding matter-only example reaches \(c_s=c\) at \(I=338.697/{\rm Mpc}^2\) and \(c_s^2\simeq2c^2\) at twice this density. The former is \(8.39\times10^9 I_0\), equivalent in rest charge to \(z=2031\). This is an existence example of the continuum action at nonzero positive curvature, with no claim about likely cosmological patches or the radiation-era transfer function.
* With shear compensation at positive \(R\), \(G_b\to6T/(1-T)>0\), and \(\omega^2/k^4\to16S_c/G_b>0\). These waves have real frequency and unbounded continuum phase and group speeds. A physical cutoff or a different high-frequency completion would be needed to keep a finite propagation cone. For the two-sided even \(F\), negative \(R\) gives \(T>1,\ G_b<0\) in the high-\(k\) limit and the extra fast mode has wrong kinetic and gradient-to-kinetic signs. The one-sided version eliminates this negative-curvature modification; the positive-curvature \(k^4\) dispersion remains.

For numerical reference, fix \(I=149.85I_0\), \(4K\rho_b=2I/X\), and solve the zero-expansion Hamiltonian constraint \(R=2\Lambda+2E+2I/X\). This is an explicit **rest-charge** comparison, not an inversion of KR1's energy-density target. On the canonical calibration the physical scalar speeds and local response masses are

| Denominator | \(u\) | \(M_{\rm fixed\,R}=Q/\sqrt{2A}\), Mpc⁻¹ | Uncompensated scalar UV speed | Uncompensated \(c_T/c-1\) | Compensated asymptotic phase-speed \(c\) wavelength |
|---|---:|---:|---:|---:|---:|
| Affine | 1.000146 | 6.862 | 0.1743 km/s | \(-1.8344\times10^{-8}\) | 0.2594 pc |
| Concave | 1.480167 | 10.006 | 29.51 km/s | \(-2.675\times10^{-8}\) | 53.05 pc |

The last column translates the asymptotic \(k^4\) coefficient into a length and does not supply an action cutoff. The Hamiltonian includes an independent spatial-curvature perturbation \(G\delta R\), where \(G=0.1560/0.3981\) for affine/concave \(D\). A clamped \(\delta R=0\) at turnaround gives \((k^2+M_{\rm fixed\,R}^2)\alpha=K\delta\rho_b\). Self-consistent gravity evolves \(\delta R\). In particular the finite-time ordinary density and kinetic-charge transfer have no single threshold determined by \(M_{\rm fixed\,R}\). The one-sided version admits the same positive-curvature runs. [Finite-time tests](TRANSFER.md)
