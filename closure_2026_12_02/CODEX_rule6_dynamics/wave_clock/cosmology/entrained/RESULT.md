# Capped entrainment lowers the homogeneous BBN cost by about 16%

With the bounded frame coupling specified below, a nearly circular homogeneous wave at \(10^{-20}\) eV gives **\(X_{\rm BBN}=0.023632\)** on the canonical footing. Its wave energy increases the BBN Hubble rate by 1.18%. Independent bounds for the same trajectory give **\(0.999873<E/I<1.000479\)** at recombination and **\(|P/E|<2.78\times10^{-5}\)** throughout \(100\le z\le3400\). The corresponding canonical-wave excess was 0.028099. At the two smaller masses inherited from the earlier galaxy and cosmology tests, this trajectory has \(X=15713.2\) and \(36.0621\), both far above 0.067. These two masses are used as benchmarks. Entrainment changes the perturbation theory, so their original halo and structure-growth interpretations require independent tests in the modified action. [Canonical background comparison](../background/RESULT.md) · [Fitted masses](../../growth/RESULT.md) · [Archived BBN and C1 criteria](../../../../../closure_2026_11_08/KR1_running_k_mass/FROZEN_CRITERIA.md)

| Mass | Canonical BBN excess | Alternate BBN excess | Canonical BBN \(H/H_{\rm rad}\) | Canonical bound on \(E/I\) at z=1100 |
|---|---:|---:|---:|---:|
| Prior turnaround upper mass, \(1.3253\times10^{-24}\) eV | 15713.2 | 15702.0 | 125.356 | 0.999719–1.000633 |
| Prior cosmological wavelength lower mass, \(7.554\times10^{-23}\) eV | 36.0621 | 36.0496 | 6.08787 | 0.999850–1.000501 |
| \(10^{-20}\) eV | 0.0236316 | 0.0236221 | 1.01175 | 0.999873–1.000479 |

On the near-circular family initialized at \(A=20\) the BBN limit is crossed at \(4.99256\times10^{-21}\) eV, or \(4.99122\times10^{-21}\) eV for the alternate footing. At these masses, changing the launch to \(A=100\) gives \(X=0.067000044\) on both footings. The canonical-wave family crossed at \(5.60362\times10^{-21}\) eV. The cap changes this initial-state family's threshold by 11%. It gives a concrete homogeneous success at the heavier mass. Exclusion over all possible radial excitations is a different claim. [Both launch choices and numerical checks](results.json)

## Hamiltonian and exact homogeneous integration

Use \(I=I_0/a^3>0,\ Y=f^2,\ q=Q_D(Y),\ K={\cal K}(q),\ q_s=1+\lambda_D^{-1/2}\). Inverting the D0 law gives \(I_D(Y)=Yq\), \(dK/dY=Yq\,dq/dY\), and \(0\le K\le K_{\max}=2\mu^2/\lambda_D\). Set \(Y_s=2\mu^2/\sqrt{\lambda_D}\), \(b=Y/[(Y+Y_s)q^2]\), \(D=1+b\), \(b_s=1/q_s^2\), \(B=1+b_s\). The stated homogeneous Hamiltonian and pressure are

\[
 E=\dot f^2/(2m^2)+U(I,Y),\qquad
 U=q I-K+\frac{(I-Yq)^2}{2Y D},\qquad
 P=\dot f^2/(2m^2)+I U_I-U.
\]

This form keeps the charge fixed in the radial variation. The physical phase rate is \(U_I=(I/Y+bq)/D>0\). The radial equation is \(\ddot f+3H\dot f+2m^2 fU_Y=0\). Radiation, baryons and the cosmological constant have the same normalizations as in the canonical background, and the scalar's full \(E\) enters the Friedmann equation. Isotropy sets the polarization to zero and aligns the frame with the homogeneous fluid. The calculation concerns this specified homogeneous charge sector. [Canonical variables and sources](../background/RESULT.md)

Introduce a complex coordinate for the radial evolution, with the auxiliary angular rate \(-mI/(\sqrt B Y)\). This coordinate encodes the conserved charge in a Wronskian; the physical phase rate remains \(U_I\). Set \(\omega=mq_s/\sqrt B\), \(A=a/a_*\), \(a_*^2=H_{100}\sqrt{\omega_r}/\omega\), \(I_*=I_0/a_*^3\), \(w=f\sqrt{q_s/I_*}\exp(i\varphi_{\rm aux}),\ v=A^3dw/d(\omega t)\). Then \(-\mathrm{Im}(w^* v)=1\). With \(x=I/Y\), the squared oscillator frequency in units of \(\omega^2\) is

\[
 \nu=\frac B{q_s^2}\left[
 \frac{q^2}D+\frac{x^2(b-b_s)}{BD}
 -\frac{(x-q)^2\,Y b'}{D^2}+\frac{2b\,Yq'(x-q)}D\right].
\]

It follows by adding the auxiliary centrifugal acceleration \(m^2 x^2/B\) to \(2m^2U_Y\). The equations integrated in \(\ln A\) are \(w'=v/(A^3h),\ v'=-A^3\nu w/h\), where \(h=H/\omega\) is obtained from the Friedmann constraint. The code also evolves \(d\ln E/d\ln a=-3(1+P/E)\) independently. At \(A=100\) the rescaled oscillator \(Z=A^{3/2}w\) has \(Z=1,\ dZ/d(\omega t)=-i\). This chooses the radial initial state. Neither the homogeneous equations nor the conserved charge choose it.

For \(Y\gg Y_s\), \(q\rightarrow q_s\), \(b\rightarrow b_s\) and \(\nu\rightarrow1\). To leading order,
\[
 U_{\rm sat}=\frac{I^2}{2BY}+\frac{q_s^2 Y}{2B}+\frac{b_s q_s I}{B}.
\]
The first two terms describe an oscillator at mass scale \(mq_s/\sqrt B\) and effective comoving charge \(I_0/\sqrt B\) in the radial canonical units. The last term has zero pressure. The D0 bounded potential offset gives small absolute corrections. The independent implementation of this saturated case reruns the Friedmann evolution with both its wave and its pressureless energy present. The maximum measured relative difference from the full equation in BBN \(X\) is below \(8\times10^{-12}\), below the integration error. This comparison applies along these dense trajectories only. [Full and saturated calculations](entrained.py)

## Controlling late-time energy and pressure

The following bounds avoid propagating a phase error through all late oscillations. At fixed \(x=I/Y\) the departure of the Hamiltonian from degree-one homogeneity is
\[
 R=I U_I+Y U_Y-U=K+Y b (Yq')(x-q)/D-Y(Yb')(x-q)^2/(2D^2).
\]
For abundance use \(\bar E=E+K_{\max}\) and \(D_f=f\dot f/m^2\). The shifted energy bounds \(\dot f^2/(2m^2)+Y/4\le\bar E\) and \(I^2/(4Y)\le\bar E\) from the individual positive Hamiltonian terms, using \(D<2\) or the weaker \(D\le2\) for the positive branch. Thus \(|D_f|\le\sqrt2\,\bar E/m\). With \(J=a^3(\bar E+3H D_f/2)\),
\[
 \dot J=a^3[3\dot H D_f/2-3H(R-K_{\max})].
\]
Bootstrap \(E/I\le2\) through recombination. Then \(x<8.01\), \(Y\ge I_{1100}/8.01\), and direct differentiation of \(q,b\) bounds \(|R-K_{\max}|\) by \(K_{\max}+9.1Y|Yq'|+(9.1)^2Y|Yb'|/2\). The script evaluates uniform upper bounds for the latter terms. Write this residual bound as \(B_r\), and \(j_s=3\sqrt2 H_s/(2m)\) at launch. Integrating the virial identity with \(\dot H\le0\) gives
\[
 (1-j_s)^2 a_s^3\bar E_s-B_r a_f^3\le a_f^3\bar E_f\le
 [(1+j_s)a_s^3\bar E_s+B_r a_f^3]/(1-j_s).
\]
All upper bounds stay strictly below the bootstrap limit through recombination. The table gives the intervals for the unshifted energy.

For instantaneous pressure, work with \(Z\) in dimensionless proper time, \(s=|Z|^2\), and the unit Wronskian. Let \({\cal E}_0=(|Z'|^2+s)/2\). The exact oscillator potential differs from \(s/2\) by
\[
 dW=\frac{B}{q_s I}(U-U_{\rm sat}),\qquad
 \left.\frac{\partial dW}{\partial\ln A}\right|_s=-\frac{3BR}{q_s I}.
\]
The exact oscillator energy \({\cal H}={\cal E}_0+dW\) obeys
\[
 {\cal H}'=-\Delta_g\,\mathrm{Re}(Z^*Z')+\partial_{\ln A}dW\,(\ln A)',\qquad
 \Delta_g=3/(4A^4)+9\epsilon p/4-9\ell/4.
\]
Here \(p=P/(q_s I_*),\ \epsilon=q_s I_*/(3\omega^2),\ \ell=\Lambda/(3\omega^2)\). Under the bootstrap \({\cal E}_0\le1.001\), unit charge gives \(0.95I<Y<1.05I\) and \(|x-q|,|x-q_s|<0.051\). Throughout \(100\le z\le3400\) and the connecting interval to launch, the residuals thus obey \(|dW|<2.50\times10^{-11}\) and \(\int |\partial_{\ln A}dW|\,d\ln A<2.50\times10^{-11}\) for the canonical parameters. The code gives the expressions in terms of \(Y_s,K_{\max}\) and the interval's minimum charge density. In particular the integral depends on \(1/I\propto a^3\), with no multiplication by the number of oscillations.

Since \(|\mathrm{Re}(Z^*Z')|\le\sqrt{{\cal E}_0^2-1}\), comparison after absorbing both residual bounds gives
\[
 \mathrm{arcosh}({\cal E}_0)\le
 \mathrm{arcosh}\!\left[1+2\sup|dW|+\int|\partial_{\ln A}dW|\,d\ln A\right]
 +\int |\Delta_g|\,d(\omega t).
\]
The last integral uses \(h\ge A^{-2}\), the bootstrap kinetic-energy bound and \(|P|\le E+2K_{\max}\). The resulting upper bounds close the bootstrap. Substitution in the exact pressure gives \(|P/E|\le0.000367,\ 0.0000583,\ 0.0000278\) respectively at the turnaround, cosmological and heavier benchmark masses. This controls the homogeneous pressure before averaging. It supplies no test of the inhomogeneous perturbation response.

## Verification

Independent 55-digit differentiation of the fixed-charge Hamiltonian tests the oscillator force, energy correction and pressure correction at four amplitudes \(Y/Y_s\) between 0.002 and \(10^{12}\) and three \(I/Y\) ratios from 0.04 to 11. The worst error normalized by \(\max(1,|\mathrm{reference}|)\) is below \(1.4\times10^{-14}\). Maximum charge drift is below \(1.8\times10^{-7}\) and the independent integrated energy agrees within \(9\times10^{-8}\) in the six tabulated histories. The output also records a tighter time integrator run for each case. Replay with `python3 -B entrained.py /tmp/capped-wave-background.json`. [Code](entrained.py) · [Results and hashes](results.json)
