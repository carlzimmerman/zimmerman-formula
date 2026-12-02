# Curvature response of a conserved clock

The proposed bounded switch multiplying \(I^2\) has **negative kinetic susceptibility at the native turnaround**. A convex perspective preserves the flat theory and removes that failure. For the affine curvature scale it has a further limitation: at zero expansion, allowing intrinsic curvature and baryons to respond to the local clock density removes the apparent compliance increase. A concave curvature scale provides a counterexample to this second obstruction. The Milky Way clock-rate bound below applies to both repairs. These are tests of modified local actions. [Original field equations](../../../../closure_2026_11_06/QX17_covariant_field_equations/RESULT.md) · [DBI kinetic sector and turnaround definition](../../../../closure_2026_11_08/KR1_running_k_mass/RESULT.md)

## Local Legendre map

Use the clock's intrinsic three-curvature \(R\), positive kinetic charge \(I\), normalized energy \(E\) and chemical potential \(Q=E_I\). The clock term in the ADM integrand is \(2P=2(IQ-E)\), beside the Einstein term \(R\). Write \(b=2(1+1/5.41)\), \(B=2\Lambda+bI\), \(u=R/B\) and \(\beta=bI/B\). For \(\delta E=A I^2 S(u)\), \(A=1/(4m_T^2)\) and \(S=u^4/(1+u^4)\), direct variation at fixed curvature gives
\[
 \delta E_{II}/A=2S+(2\beta^2-4\beta)uS'+\beta^2u^2S'',\quad
 \delta E_{IR}/A=(I/B)[(2-\beta)S'-\beta u S''],\quad
 \delta E_{RR}/A=(I/B)^2 S'' .
\]
At \(u=1\), the first expression is \(1-4\beta+\beta^2\), negative for \(\beta>2-\sqrt3\) in the allowed interval. At the unamended, energy-matched turnaround charge \(\beta=0.98572\) for both calibrations. At \(u=1\) and \(m_T=20\,{\rm Mpc}^{-1}\), the *total* \(E_{II}\) is about \(-0.001232\,{\rm Mpc}^2\), including positive bare susceptibility \(9.79\times10^{-8}\,{\rm Mpc}^2\). This locally reverses the positive-density Legendre response.

There is a global obstruction for this product ansatz. Suppose \(S\) is smooth, nonnegative, positive somewhere on the positive axis, bounded at large positive argument and \(S(u)=o(u^2)\) at zero. For fixed \(R=bL\), write \(I=Ly\). As \(L\to\infty\) the fixed-\(R\) second derivative converges at every positive \(y\) to \(A f''(y)\) with \(f(y)=y^2 S(1/y)\). This function is positive somewhere and tends to zero at both ends of the positive half-line. Convexity throughout would bound it by chords with both endpoints approaching zero. Thus \(f''<0\) somewhere. The DBI baseline has \(E_D''(Ly)\to0\) and cannot restore global positivity along that ray. The proof concerns this degree-two product and permits other functional forms.

For the alternative \(\delta E=\epsilon B\phi(R/B)\), take \(\epsilon=1/\lambda_D\) and \(\phi=(1+u^4)^{1/4}-1\). Then
\[
 \phi'=u^3(1+u^4)^{-3/4},\quad
 \phi''=3u^2(1+u^4)^{-7/4},\quad
 \chi=u\phi'-\phi=1-(1+u^4)^{-3/4}.
\]
The correction starts at fourth order about flat spatial slices. Its Hessian is \(k(-bu,1)(-bu,1)^T\) with \(k=\epsilon\phi''/B\ge0\). The full \(E_{II}=E_D''+kb^2u^2\) is positive. On eliminating \(I\) at fixed \(Q\), \(P_{RR}=-kE_D''/(E_D''+kb^2u^2)\le0\). On either sign of curvature the isolated ADM tensor gradient coefficient \(1-2E_R=1-2\epsilon\phi'\) is positive; it exceeds one for negative curvature. The pure Einstein tensor kinetic coefficient is one. These signs are local checks; the coupled scalar characteristic spectrum requires the constraints and the polarization sector.

## Two different constrained responses

Consider a family of homogeneous isotropic zero-expansion patches with no polarization. Vary their clock and baryon densities adiabatically, fixing \(e_b/I=1/5.41\). The lapse constraint is \(R=2\Lambda+2E+2e_b\). Let \(V=E_D-I\), \(Q_D=E_D'\), and \(p_D=IQ_D-E_D\). For the affine scale it implies
\[
 u-2\epsilon\phi(u)=1+2V/B,\qquad
 \frac{du}{dI}=\frac{2[2\Lambda(Q_D-1)+bp_D]}{B^2(1-2\epsilon\phi')}\ge0,\qquad
 \frac{dQ}{dI}=E_D''-\epsilon b u\phi''\frac{du}{dI}\le E_D'' .
\]
The branch has \(u>0\). This result holds for any smooth convex perspective satisfying these sign conditions. For the displayed shape \(du/dI\) falls as \(I^{-2}\) at high density, whereas \(E_D''\) falls as \(I^{-3}\). The tangent susceptibility changes sign near \(I/I_0=635.65/635.98\), canonical/alternate. This is a derivative *among zero-expansion patches*, distinct from the time derivative along one cosmological patch or the fixed-curvature derivative entering the local Legendre transform.

A constructive comparison replaces \(B\) inside the interaction by \(D=2\Lambda+bTI/(T+I)\), choosing \(T=\epsilon m_T^2\) using the two existing constants. It requires no halo radius, fold index or spatial fitting function. Now
\[
 \operatorname{Hess}(\delta E)=
 (\epsilon\phi''/D)(-D'u,1)(-D'u,1)^T+
 \operatorname{diag}(-\epsilon D''\chi,0).
\]
Both terms are positive semidefinite because \(D''<0\). The full density Hessian stays positive, the fixed-\(Q\) curvature coefficient remains nonpositive by the Schur complement, and the tensor gradient remains positive. The extra positive term improves the adiabatic tangent near turnaround. The following canonical comparison solves for the amended density and curvature at \(E_{\rm ta}=149.85E_D(I_0)\). The alternate numbers are in the machine-readable results.

| At the stipulated turnaround energy | Affine scale | Concave scale |
|---|---:|---:|
| \(u\) | 1.000146 | 1.480165 |
| \(E_{II}\) at fixed \(R\), Mpc² | 0.0106235 | 0.00499553 |
| \(dQ/dI\) among adiabatic turnaround data, Mpc² | \(7.53\times10^{-8}\) | 0.00143330 |
| \(Q/\sqrt{2E_{II}}\), Mpc⁻¹ | 6.86 | 10.01 |
| \(Q/\sqrt{2\,dQ/dI}\), Mpc⁻¹ | 2577.18 | 18.68 |

Holding the baryon energy fixed while imposing the same lapse constraint gives a third direction; for the affine case its canonical derivative is 0.00165715 Mpc². These alternatives exhibit the response dependence on the perturbation being posed. Identifying any of these proxies with a physical Jeans scale requires the perturbation equations.

## A stationary Milky Way

For both scales \(D=B\) and \(D=2\Lambda+bTI/(T+I)\), one has \(0\le D'\le b\) and
\[
 Q_D(I)-\epsilon b\le Q=Q_D(I)-\epsilon D'\chi\le Q_D(I)<1+1/\sqrt{\lambda_D}=Q_{\rm cap}.
\]
This inequality permits arbitrary signed intrinsic curvature and spatial curvature gradients. For a stationary clock the exact endpoint identity is \(N_iQ_i\Gamma_i=N_oQ_o\Gamma_o\). If the outer kinetic charge is at least today's cosmic mean, even the most favorable endpoint curvatures allow only \(c^2\log[Q_{\rm cap}/(Q_D(I_0)-\epsilon b)]\), **7165.39/7159.86 (km/s)²**. The corresponding bare bound was 597.35/597.11. The weak-field disk interpretation of the 8–20 kpc rotation curves instead requires 44,401–45,889 (km/s)². [Rotation-curve calculation and assumptions](../../family_clock/PHASE.md) · [Eilers et al.](https://arxiv.org/abs/1810.09466) · [Ou et al.](https://arxiv.org/abs/2303.12838)

| Curve | Minimum inner clock speed for cosmic outer charge, canonical / alternate (km/s) | Maximum outer charge / cosmic for aligned inner clock |
|---|---:|---:|
| Eilers | 272.90 / 272.92 | 0.12543 / 0.12540 |
| Ou | 278.29 / 278.31 | 0.12303 / 0.12299 |
| Project DR4 | 275.00 / 275.02 | 0.12448 / 0.12445 |

The speeds refer to the clock relative to static observers. The tracer measurements determine the gravitational-work input. A separate term with \(I\)-dependent coefficient multiplying extrinsic shear squared changes the chemical relation on shearing leaves. On aligned static slices the shear vanishes and the work obstruction survives such an amendment; a tilted-clock speed bound then requires control of its shear-dependent contribution.

Allowing the full inner DBI pole and the largest curvature shift still fails the native work test in **120 of 1,173** grid cases. At redshifts 0, 2.2, 3, 4.4 the counts are 36, 12, 0, 0 on canonical and 43, 24, 5, 0 on alternate. This version needs no interior charge cap. Imposing the earlier generous cap gives the same counts. The old bare D0 rule excluded 1,029. A surviving case still requires a global solution. More generally, the work bound depends on the interaction through \(\epsilon\sup|D'|\sup\chi\). Bounded \(|\phi'|\) or positive susceptibility alone does not bound \(\sup\chi\): for example, the convex even function \((2/\pi)[u\arctan u-\ln(1+u^2)]\) starts at fourth order, has \(|\phi'|<1\), and has logarithmically unbounded \(\chi\). The all-curvature positivity of \(Q\) would need a separate check for this example.

Metric variation matters to the static radial equations. With \(C=1-2E_R\), \(F=R-2\Lambda+2P\) and zero shift/extrinsic curvature, the intrinsic metric terms are \(C R_{ij}-h_{ij}F/2+(h_{ij}D^2-D_iD_j)(NC)/N\). A small bound on \(|1-C|\) supplies no bound on this Laplacian. At fixed static metric a clock perturbation changes a constant-clock surface to a graph; its induced metric changes by \(-N^2\partial_i\delta t\partial_j\delta t\), which starts at second order. Thus intrinsic-curvature variation supplies no new first-order shift charge on the aligned static background. The existing polarization contribution to total charge must still be included.

## A tensor propagation check

For the uncompensated two-derivative tensor sector, local \(c_T/c=\sqrt{1-2\epsilon\phi'}\) relative to the clock normal. At \(u=+1\) the deficit is \(1.83\times10^{-8}\). Twelve proper kpc of such a static region would delay a geometrical-optics gravitational wave by 22,653/22,634 seconds relative to light. Negative curvature changes the sign. In the weak-field, static, low-redshift approximation the leading propagation delay is \(\epsilon\int\phi'(u)\,d\ell/c\). A ten-second propagation allowance corresponds to about 3.15 pc of signed, weighted path. The observed GW170817/GRB 170817A arrival difference was 1.74 ± 0.05 seconds. An application here requires the intrinsic source lag, actual curvature and clock along that sightline, possible cancellations and validity of the tensor action at the observed frequencies. A kinetic amendment restoring a luminal tensor cone removes this discriminator. [GW170817 joint observation](https://arxiv.org/abs/1710.05834)

Run `python3 -B check.py` here. SymPy checks the Hessian and derivative identities. The 50-digit calculation compares the independent implicit and explicit turnaround derivatives, checks outer density inversion, and records the source hashes. [Calculation](check.py) · [Results](results.json)
