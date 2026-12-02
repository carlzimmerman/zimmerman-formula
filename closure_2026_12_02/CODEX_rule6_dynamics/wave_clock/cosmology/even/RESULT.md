# The orientation-even wave passes BBN and recombination abundance on one trajectory

At \(m=10^{-20}\) eV the full orientation-even homogeneous equations give a canonical **BBN excess \(X=0.02735932\)** against the archived limit 0.067. On the same trajectory a bound through \(z=1100\) gives **\(0.9998658\le E/I\le1.0004856\)**, inside the required interval \([0.999,1.001]\). The alternate footing gives \(X=0.02734830\) and \(0.9998657\le E/I\le1.0004855\). The calculation uses the exact density-dependent coupling, positive charge and the wave's contribution to the expansion rate. A radial-energy bound also gives instantaneous **|P/E| ≤ 0.000108** throughout redshifts 100–3400 on this trajectory, below the C1(a) limit 0.001. These results establish B1b, C1(a) and C1(c). The finite-wavenumber gate C1(b), perturbation growth, galaxy dynamics and the origin of the net charge have separate requirements. [Frozen B1b and C1 definitions](../../../../../closure_2026_11_08/KR1_running_k_mass/FROZEN_CRITERIA.md) · [Two-footing results](results.json)

| Mass benchmark | Canonical BBN \(X\) | Alternate BBN \(X\) | Canonical BBN \(H/H_{\rm rad}\) | Canonical C1(c) interval |
|---|---:|---:|---:|---:|
| \(10^{-20}\) eV | 0.02735932 | 0.02734830 | 1.0135913 | 0.9998658–1.0004856 |
| Prior cosmological wavelength mass, approx. \(7.554\times10^{-23}\) eV | 41.7581 | 41.7436 | 6.53897 | 0.9998459–1.0005054 |
| Prior turnaround mass, approx. \(1.3253\times10^{-24}\) eV | 18205.15 | 18192.17 | 134.930 | 0.9997288–1.0006227 |

At the heavy mass the wave itself is stiff at BBN, \(P/E=0.9999671\). Its fractional contribution is small enough to pass. The light control trajectories fail B1b. Their masses come from earlier tests in a different kinetic action; the table does not assign those original perturbation or halo results to this action. At the BBN threshold of the family initialized at \(A=16\), the canonical mass is \(5.50483\times10^{-21}\) eV, or \(5.50335\times10^{-21}\) eV for the alternate footing. The primary \(A=100\) launch at each of those masses gives \(X=0.06699962\). The threshold is conditional on the radial initial state. [Earlier masses and calibrations](../../growth/RESULT.md) · [Physical parameters](../../growth/results.json)

## Charge inversion and the radial evolution

Use \(E=8\pi G\rho_\psi\), \(P=8\pi G p_\psi\), \(Y=f^2\). Let \(q=Q_D(Y)\) be the algebraic D0 rate with \(I_D(Y)=Yq\), \(q_s=1+1/\sqrt{\lambda_D}\), \(Y_s=2\mu^2/\sqrt{\lambda_D}\), and \(\alpha=.05\exp(-Y_s/Y)\). Write \(F(s)=\sqrt{1+s^2}-1\) and \(s=Q^2/q^2-1\). The exact homogeneous action has radial kinetic term \(T=\dot f^2/(2m^2)\) and phase part
\[
 L(Y,Q)=YQ^2/2-V(Y)+\alpha Y q^2 F(s)/2 ,
 \qquad V'(Y)=q^2/2 .
\]
For the orientation-even spatial completion, the other specified operators vanish on the homogeneous aligned background. Isotropy permits zero spatial polarization. Here \(Q\) denotes the true positive phase rate, which changes along the orbit. [D0 potential and conventions](../../covariant/RESULT.md)

Set \(x=I/Y\) with \(I=I_0/a^3\). Variation of the phase gives
\[
 x=Q[1+\alpha F'(s)],\quad
 \frac{dx}{dQ}=1+\alpha\left[F'(s)+\frac{2(1+s)}{(1+s^2)^{3/2}}\right]\ge 1-\alpha\ge0.95 .
\]
There is a unique positive \(Q\) for every \(I,Y>0\), between \(x/(1+\alpha)\) and \(x/(1-\alpha)\). The numerical root is checked in this equation. Let \(U=IQ-L\) be the fixed-charge Legendre transform. Then \(E=T+U\), \(P=T+L\), and \(U_Y=-L_Y|_Q\). Writing \(\eta=Y_s/Y\) and \(k=Yq'/q\) gives
\[
 2U_Y=-q^2\left[s+\alpha\left\{(1+\eta)F(s)+
 2k\left(F(s)-(1+s)F'(s)\right)\right\}\right].
\]
The code evaluates the last combination as \((1-s)/\sqrt{1+s^2}-1\) to avoid cancellation. It advances \(\ddot f+3H\dot f+2m^2 fU_Y=0\) together with
\[
 3H^2=E+8\pi G\rho_{b0}/a^3+3H_{100}^2\omega_r/a^4+\Lambda .
\]
No kinetic susceptibility from a previous wave model enters this equation or the C1(c) estimate.

Choose \(a_*^2=H_{100}\sqrt{\omega_r}/(m q_s)\), \(A=a/a_*\), \(I_*=I_0/a_*^3\), and \(w=f\sqrt{q_s/I_*}\). All six primary runs set \(A^{3/2}w=1\) and \(d(A^{3/2}w)/dt=0\) at \(A=100\), an explicit choice of physical amplitude and radial velocity at fixed charge. In particular \(\dot f=-3Hf/2\) and the initial Friedmann constraint is solved with that kinetic energy included. The same initial data can be evolved backward to BBN and forward to recombination. \(I_0=3H_{100}^2\omega_c\) comes from the original F1A footing. KR1's implemented \(a_B=[1+10^5\,{\rm eV}/(k_B\,2.7255\,{\rm K})]^{-1}\) and fixed \(\omega_r\) are used. Direct radial integration uses \(\ln w\) and its comoving radial momentum. At the heavy BBN endpoint \(Q=7.9154\), well above the algebraic circular rate. [Implementation](even.py) · [F1A calibration](../../../../../closure_2026_11_07/F1A_primary_cmb_audit/f1a.json)

## Bounding C1(c) along the same trajectory

For \(a\) from launch to recombination, define \(D=f\dot f/m^2\), \(J=a^3(E+3HD/2)\). Conservation and the radial equation give
\[
 \dot J=a^3[3\dot H D/2-3H R],\qquad
 R=I U_I+Y U_Y-U=L-YL_Y
 =K-\frac{\alpha Yq^2}{2}
 [\eta F+2k(F-(1+s)F')],
\]
where \(K=YV'-V\) lies between zero and \(K_{\max}=2\mu^2/\lambda_D\). Raychaudhuri gives \(\dot H\le0\) since \(E+P=2T+IQ\ge0\) and the other material densities have nonnegative enthalpy.

Writing \(\alpha_0=.05\), the inequalities \(F(s)\le|s|\), \(V(Y)\ge Y/2\) and the supremum defining \(U\) give
\[
 E\ge T+\frac{I^2}{2(1+\alpha_0)Y}+c_0Y,\qquad
 c_0=(1-\alpha_0 q_s^2)/2>0.
\]
In particular \(|D|\le E/[m\sqrt{2c_0}]\). Bootstrap \(E/I\le2\) to obtain \(x\le4(1+\alpha_0)\), \(Y\ge I_{1100}/[4(1+\alpha_0)]\), and an explicit upper bound on \(Q\). This bounds \(|R|\) by a constant \(R_0\). The script evaluates the displayed formula termwise using \(Y\eta=Y_s\), \(|F-(1+s)F'|<3\), and \(Y^2 q'\le2(q_s-1)Y_s^2/Y_{\min}\) on this interval. With \(j=3H_{\rm launch}/[2m\sqrt{2c_0}]\), integrating the virial identity yields
\[
 (1-j)^2\frac{E_{\rm launch}}{I_{\rm launch}}-\frac{R_0}{I_{1100}}
 \le \frac{E}{I}
 \le\frac{(1+j)E_{\rm launch}/I_{\rm launch}+R_0/I_{1100}}{1-j}.
\]
For example, the upper inequality follows by differentiating \(J/(1-3H/[2m\sqrt{2c_0}])\) and the lower by differentiating \((1-3H/[2m\sqrt{2c_0}])J\). All upper endpoints stay strictly below two, so the bootstrap holds throughout. This argument encloses the physical energy without choosing a recombination oscillation phase or substituting the high-density approximation.

## Bounding the instantaneous pressure on the heavy trajectory

Write \(r=A^{3/2}w\), let primes in this section denote derivatives in \(T=mq_s t\), and set \(G(A,r)=U(I,Y)/(q_s I)\), with \(Y=I r^2/q_s\). Let \(G_s\) be the exact Legendre potential for the *saturated orientation-even* phase Lagrangian at \(q=q_s,\alpha=.05,K=0\). Use this potential only as a comparison for the exact solution. The saturated circular equilibrium is \(r=1\), \(G_s(1)=1\). The upper Hessian bound \(d(I/Y)/dQ\le d_m=1+.05(1+2\sqrt2)\) implies strong convexity of its charge Legendre transform. Expanding the latter about \(x=q_s\), where its derivative equals \(q_s\), gives
\[
 G_s(r)-1\ge (r-r^{-1})^2/(2d_m).
\]
Thus \({\cal E}_s=r'^2/2+G_s\) controls both radial speed and displacement. The launch has \({\cal E}_s=1\).

The exact radial equation gives the comparison energy identity
\[
 ({\cal E}_s+\delta G)'=-\Delta_g r r'+\partial_{\ln A}\delta G\,(\ln A)',\quad
 \delta G=G-G_s,\qquad
 \partial_{\ln A}\delta G|_r=-3R/(q_s I).
\]
Here the symbol \(R\) is the homogeneity residual in the virial proof. The geometric term is
\(\Delta_g=3/(4A^4)+9\epsilon p/4-9\ell/4\), where \(p=P/(q_s I_*)\), \(\epsilon=q_s I_*/[3(mq_s)^2]\), and \(\ell=\Lambda/[3(mq_s)^2]\). This equation includes scalar backreaction through Raychaudhuri. The other fields impose \(h=H/(mq_s)\ge A^{-2}\).

Here are details of the uniform bounds used in the script. Bootstrap \({\cal E}_s\le1.001\) from the launch on the interval reaching \(100\le z\le3400\). Coercivity gives \(1/r_M\le r\le r_M\), with \(r_M=(\sqrt{4+b^2}+b)/2\) and \(b=\sqrt{.002d_m}\). Let \(I_m=I(z=100)\) and \(Y_m=I_m/(q_s r_M^2)\). Both optimizing phase rates lie in \([x/(1+.05),x/(1-.05)]\). Bound \(F\le F_M\) at these rates by \(s^2/2\). Set \(d_Y=(q_s-1)Y_s^2/(2Y_m)\), which bounds \(Y|q-q_s|\), and \(d'_Y=2(q_s-1)Y_s^2/Y_m\), which bounds \(Y^2q'\). Comparing the two phase Lagrangians at their optimizing rates and using \(Y|\alpha_0-\alpha|\le\alpha_0Y_s\) gives
\[
 |\delta G|\le D_0=
 [K_{\max}+(1+3\alpha_0)q_s d_Y+\alpha_0q_s^2Y_s F_M/2]/(q_s I_m).
\]
The residual formula above gives \(\int |\partial_{\ln A}\delta G|d\ln A\le D_1\), with
\[
 D_1=[K_{\max}+3\alpha_0q_s d'_Y+\alpha_0 q_s^2Y_s F_M/2]/(q_s I_m),
\]
since \(I^{-1}\propto A^3\). On the canonical heavy trajectory \(D_0,D_1<6.70\times10^{-12}\).

For completeness \(|P|\le E\) follows from \(IQ>0\), \(V\ge Y/2\) and \(|F-(1+s)F'|<3\). On the bootstrap \(E/(q_s I)\le2(1+1.5h)^2\) by the triangle inequality for \(r'-1.5hr\). If \(L,B\) are the smallest and largest \(A\) used (including launch), the script bounds \(h\le h_0=[h_F(L)+\sqrt{2\epsilon/L^3}]/[1-1.5\sqrt{2\epsilon/L^3}]\), with \(h_F\) the Hubble rate omitting this wave. Consequently
\[
 D_g=\int |\Delta_g|dT\le 3/(8L^2)+9\epsilon [2(1+1.5h_0)^2]/(4L)+9\ell B^2/8.
\]
This gives \(D_g\le4.234\times10^{-5}\). For the maximum \(M=\sup\sqrt{2({\cal E}_s-1)}\) on any partial interval starting at launch, integration gives \(M^2/2\le2D_0+D_1+r_M M D_g\). The positive quadratic root gives \(M\le8.723\times10^{-5}\), so the bootstrap closes. Finally \(|r'|\le M\), \(|r-r^{-1}|\le\sqrt{d_m}M\), and monotonicity bounds \(|Q-q|\le|x-q|/.95\). Substituting in the exact \(P=T+L\) and using \(E\ge I-K_{\max}\) gives **\(|P/E|\le1.0792\times10^{-4}\)**. This estimate is for instantaneous pressure over the full interval, with no phase or cycle averaging.

## Why the old finite-wavenumber gate cannot be transferred

The complete orientation-even action also uses a spatial tilt coupling with coefficient \(\epsilon_t=10^{-4}\). About a homogeneous charged background, a prescribed-metric transverse frame variation has the local tilt restoring coefficient \(KD=\alpha\epsilon_t Y Q^2 g(z)/2\) in the archive's density units, where \(z=Q^2/q^2\), \(g=[1-4(z-1)^2]_+^4\) and \(Q\) is the true phase rate. It follows directly by expanding the projected-current term to second order in the frame velocity. This coefficient vanishes outside \(1/2<z<3/2\). Inside that band, using \(E\ge c_0Y\), \(E\le3H^2\) and \(g\le1\) gives \(KD/H^2\le 4.5\alpha_0\epsilon_t q_s^2/(2c_0)<2.38\times10^{-5}\). Thus a Hubble-frequency perturbation lies far above the regime \(\omega_{\rm pert}^2\ll KD\) needed to eliminate the frame adiabatically and reuse the native response. This is a comparison of instantaneous restoring coefficients. The full Einstein–frame–polarization–wave perturbations also contain expansion and time-dependent mixing; their transfer function and the primary CMB spectrum have not been computed here. [Orientation-even action and tilt audit](../../even_frame/AUDIT.md) · [Frame response and units](../../frame_action/RESULT.md)

## Verification and initial-state sensitivity

The constitutive map and Hamiltonian are checked against direct 55-digit derivatives of the phase Lagrangian at 24 points spanning \(Y/Y_s=0.002\) to \(10^{12}\) and \(I/Y=0.02\) to \(10^5\). The independent checks cover \(I=L_Q\), \(2U_Y=-2L_Y\), \(P-T=L\) and \(E-T=IQ-L\). A second calculation freezes \(q=q_s\) and \(\alpha=.05\) and drops the asymptotic potential offset. Its BBN excess agrees with the full value to about the time-integration accuracy along the dense tested trajectories. The high-density surrogate is not used in the table.

A separate evolved copy of \(\ln E\) satisfies \(d\ln E/d\ln a=-3(E+P)/E\). Its deviation from the algebraic energy remains below \(2.7\times10^{-8}\) in the six primary runs. The largest relative change in primary BBN excess after tightening integration tolerances is below \(5\times10^{-9}\). The script also reruns with \(\alpha=0\) against an independent Cartesian canonical-wave solver and perturbs the heavy launch amplitude by \(\pm0.0002\). Strict margins at the successful trajectory imply success in a neighborhood by continuous dependence. The chosen charge and near-circular launch still require physical preparation. Replay in this directory with `python3 -B even.py /tmp/even-wave-background.json`. [Code](even.py) · [Histories, controls and input hashes](results.json)
