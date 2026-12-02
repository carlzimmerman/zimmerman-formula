# A charged wave can pass the homogeneous BBN and dust tests at a heavier mass

The canonical D0 wave with \(m=10^{-20}\) eV admits a self-gravitating, spatially flat homogeneous trajectory with **BBN excess \(X=0.02810\)** against the frozen upper limit 0.067. A bound on the exact homogeneous oscillator gives **\(|p/\rho|<0.000247\)** throughout \(100\le z\le3400\), and present **energy per conserved charge between 1.0001741 and 1.0001757** in native rest-energy units. Both inequalities have margin and nearby initial states also pass. The conditional BBN crossing on the specified near-circular late-state family occurs at **\(5.60362\times10^{-21}\) eV** on the canonical footing and **\(5.60212\times10^{-21}\) eV** on the alternate footing. This is about 4,230 times the upper mass for halving the 234 kpc turnaround self-response. No new halo capture mechanism follows from the homogeneous solution. [Wave growth and turnaround](../../growth/RESULT.md) · [Inputs and results](results.json)

At the turnaround upper mass and at the cosmological wavelength lower mass, **all** homogeneous initial states with the required charge and recombination abundance violate the BBN limit under the assumptions below. The backreaction-inclusive bound gives \(X\ge2012.57\) and \(X\ge5.1940\), respectively, even when the radial initial conditions can vary freely. The calculations use KR1's single-temperature B1b excess test and its C1 homogeneous abundance and pressure criteria. Primary CMB spectra, perturbative hold, a BBN reaction network, and the origin of the net charge are separate tests. [KR1 frozen criteria](../../../../../closure_2026_11_08/KR1_running_k_mass/FROZEN_CRITERIA.md)

## Equations, background and independent initial data

Write \(E=8\pi G\rho_\psi\), \(P=8\pi G p_\psi\), \(Y=|\psi|^2\), \(Q_* =1+1/\sqrt{\lambda_D}\), and keep the complete homogeneous canonical wave Lagrangian. The D0 map defines \(Q_D(I)=1+z/\sqrt{1+\lambda_D z^2}\) with \(z=I/(2\mu^2)\). Its Legendre energy is \(E_D=I+I z/[1+\sqrt{1+\lambda_D z^2}]\), and \(V(Y)=E_D(I)-IQ_D(I)/2\) at \(Y=I/Q_D(I)\). In flat FLRW, \(P^\mu_{\rm pol}=0\) solves the native polarization equation by isotropy. With signature \((-+++)\) and proper time,

\[
 \ddot\psi+3H\dot\psi+2m^2V'(Y)\psi=0,\quad
 E=|\dot\psi|^2/(2m^2)+V,\quad P=|\dot\psi|^2/(2m^2)-V,
 \qquad -a^3\mathrm{Im}(\psi^*\dot\psi)/m=I_0 .
\]

Friedmann uses \(3H^2=E+8\pi G\rho_{b0}a^{-3}+3H_{100}^2\omega_r a^{-4}+\Lambda\). The cosmological constant, baryons and radiation use the original flat D0 footing. Fixing the charge uses \(I_0=3H_{100}^2\omega_c\); a trajectory producing excess wave energy changes its actual Hubble rate. For \(a_B=[1+(10^5\,{\rm eV})/(k_B\,2.7255\,{\rm K})]^{-1}\), \(X=[E(a_B)-I_0/a_B^3]/[3H_{100}^2\omega_r/a_B^4]\). Fixed native radiation content and this temperature–scale relation are part of the archived test. The radial and angular kinetic energy are positive and the homogeneous charge forces the amplitude to stay nonzero at finite time on a finite-energy solution. The underlying parent DBI action is recovered in the algebraic radial limit. Along a finite-mass wave the true phase speed is \(I_0/(a^3Y)\), which is allowed to depart from \(Q_D(Y)\). [Potential derivation](../../covariant/RESULT.md) · [Blanchet and Skordis, Eqs. 87–89](https://arxiv.org/html/2404.06584v2#S4.SS3.SSS3) · [Earlier Einstein–Klein–Gordon study of charged scalar cosmologies with a different potential](https://arxiv.org/abs/1310.6061)

Use \(\omega=mQ_*\), \(a_*^2=H_{100}\sqrt{\omega_r}/\omega\), \(A=a/a_*\), \(I_*=I_0/a_*^3\), \(w=\psi\sqrt{Q_*/I_*}\), \(v=A^3dw/d(\omega t)\), \(h=H/\omega\). Set \(e=E/(Q_* I_*)\), \(p=P/(Q_*I_*)\) and \(\epsilon=Q_*I_*/(3\omega^2)\). In these variables the full equations are

\[
 {dw\over d\ln A}={v\over A^3 h},\qquad
 {dv\over d\ln A}=-{A^3\over h}\,{2V'\over Q_*^2}w,\qquad
 h^2=A^{-4}+\beta A^{-3}+\ell+\epsilon e,
 \quad -\mathrm{Im}(w^*v)=1 .
\]

Here \(\beta=8\pi G\rho_{b0}/(3\omega^2 a_*^3)\), \(\ell=\Lambda/(3\omega^2)\), \(e=|v|^2/(2A^6)+V/(Q_* I_*)\). The code solves both complex quadratures, with energy and pressure in the Friedmann and continuity equations. A separate polar-coordinate integration puts charge conservation into the equations algebraically.

## Trajectories with the fitted late charge

Define \(U=A^{3/2} w\) and \(C=dU/d(\omega t)\). At \(A=40\) choose \(U=1,C=-i\). This fixes the radial mode, and is an explicit initial-state hypothesis. The conserved charge alone does not impose it. Vary it with \(U=\cosh r+e^{i\phi}\sinh r\), \(C=-i(\cosh r-e^{i\phi}\sinh r)\). Every pair has unit charge. These are exact boundary data even where an adiabatic approximation would have a small error. The subsequent constraints below use the nonlinear wave and Einstein equations.

| Canonical mass in eV | BBN \(X\), this trajectory | BBN \(H/H_{\rm rad}\) | BBN \(p/\rho\) | Lower bound on \(X\) for all states meeting C1 abundance |
|---|---:|---:|---:|---:|
| \(1.32528\times10^{-24}\), turnaround upper mass | 18,698.58 | 136.746 | >0.99999999 | 2012.57 |
| \(7.55394\times10^{-23}\), cosmological wavelength lower mass | 42.8879 | 6.62479 | >0.99999999 | 5.19399 |
| \(10^{-21}\) | 0.889110 | 1.37445 | 0.99999975 | 0.110702 |
| \(10^{-20}\) | 0.0280995 | 1.01396 | 0.999970 | 0.003538 |
| \(10^{-19}\) | 0.000883705 | 1.00045 | 0.997359 | 0.0001061 |

Stiff behavior by itself does not fail the BBN test: its energy fraction sets the Hubble-rate change. The \(10^{-20}\) eV example has \(E/I=4134.66\) at BBN while radiation remains dominant. It passes through the transition and approaches \(E/I\simeq Q_*\) by recombination. At this mass the eight evenly spaced phases at \(r=0.0003\) give \(X=0.0280830\)–0.0281160. The phase-independent late bounds at this \(r\) give \(|P/E|<0.000847\) on the C1 redshift interval and \(E/I<1.0001760\) at recombination. Strict margins and continuous dependence ensure an open neighborhood of successful initial data. The choice of a small radial excitation and the conserved cosmological charge remain input. At the cosmic lower mass, eight phases with \(r=0.02\) give \(X=41.24\)–44.60, and \(r=1\) gives 6.74–318.51. A large radial excitation can change this number considerably while also changing the late energy per charge. [Full histories and both footings](results.json)

## Starting at BBN instead

Choose the phase at BBN so \(v_B>0\) is real. Charge fixes \(w_B=(d+i)/v_B\). Use \(v_B^2=2(0.066) A_B^2/\epsilon\), and vary the radial alignment \(d\) over \(-1,0,1\). These examples all have \(X_B=0.0659932\), below the archived upper limit. Evolve the charge-reduced real amplitude and radial momentum with the full Friedmann constraint. All three light-wave initializations at the turnaround mass become potential dominated. For \(d=0\), \(E/I=1.479\times10^{12}\) and \(P/E=-0.99964\) at \(z=1100\). At the cosmic lower mass, the \(d=0\) trajectory instead enters the fast oscillatory regime. The rigorous virial bounds applied at its numerical \(H/m=0.02\) anchor give **\(642<E/I<725\)** at recombination. The alternate radial alignments give enclosing intervals 537–607 and 4559–5146. These rounded ranges describe three initializations. The analytic bound below covers the other choices at these masses. Even the heavy mass does not pass automatically when the charge and one BBN energy are specified.

For the later interval bounds let \(D=\mathrm{Re}(\psi^*\dot\psi)/m^2\), \(J=a^3(E+3HD/2)\), \(K_{\max}=2\mu^2/\lambda_D\). Then \(|D|\le E/m\) and \(\dot J=a^3[3\dot H D/2-3H(YV'-V)]\) with \(0\le YV'-V\le K_{\max}\) for D0. In an expanding flat solution \(\dot H\le0\). For \(x_s=3H_s/(2m)<1\), direct integration gives
\[
 (1-x_s)^2a_s^3E_s-a_f^3 K_{\max}
 \ \le\ a_f^3 E_f\ \le\ {1+x_s\over1-x_s}a_s^3 E_s.
\]
This also carries the small-excitation trajectory from \(z=100\) to today without sampling many oscillations. At the BBN-started strong potential-dominated benchmark, the code follows the radial solution to today directly.

## An all-initial-data inequality with scalar backreaction

With the above phase convention write \(y=\mathrm{Im}(w)\). At launch \(y_B=1/|v_B|\) and its comoving momentum vanishes. Since \(0<2V'/Q_*^2\le1\), \(h\ge A^{-2}\), integrating its equation twice up to a first possible zero gives
\[
 y(A)\ge {1-A^4/20\over |v_B|},\qquad A_B\le A<20^{1/4}.
\]
Indeed, before a zero the restoring force makes \(0\le y\le y_B\); the largest possible fractional drop is bounded by \(\int_0^A s^{-2}ds\int_0^s u^4du=A^4/20\). Positivity of the right side rules out that first zero. This step allows arbitrarily large scalar backreaction. The exact continuity equation gives \(e(A)\le e(2)(2/A)^6\) for \(A\le2\), using the positive potential. Since \(e\ge |w|^2/(2Q_*^2)\), at \(A_1=(60/7)^{1/4}\) one obtains
\[
 |v_B|^2\ge {(1-A_1^4/20)^2 A_1^6\over 128 Q_*^2 e(2)},\qquad
 X_B\ge\epsilon\left[{|v_B|^2\over 2 A_B^2}-{A_B\over Q_*}\right].
\]
It remains to bound \(e(2)\) from above using solely the C1 abundance.

In dimensionless proper time \(T=\omega t\), \(U''+(1+\Delta)U=0\), with
\[
 \Delta={2V'\over Q_*^2}-1+{3\over4A^4}
              +{9\over4}\epsilon p-{9\over4}\ell .
\]
The identity follows by eliminating \(\dot H\) using Friedmann and Raychaudhuri. The Wronskian of \(U\) has unit magnitude. Hence \({\cal E}=(|U'|^2+|U|^2)/2\ge1\) and \(|d\,\mathrm{arcosh}({\cal E})/dT|\le |\Delta|\). This last bound follows from \({\cal E}'=-\Delta\mathrm{Re}(U^*U')\) and \(|\mathrm{Re}(U^*U')|^2\le {\cal E}^2-1\), with the endpoint at one understood by continuity.

On \(A\in[L,B]\), bootstrap \({\cal E}\le2\). Define \(h_F^2=A^{-4}+\beta A^{-3}+\ell\), \(b=2\epsilon/L^3\),
\[
 h_0={h_F(L)+\sqrt b\over 1-1.5\sqrt b},\quad
 K_0=2(1+1.5h_0)^2,\quad Y_0={I_*\over 4Q_* B^3}.
\]
The triangle inequality applied to \((U'-1.5hU,U)\) gives \(e A^3\le {\cal E}(1+1.5h)^2\), since \(V(Y)\le Q_*^2Y/2\). Therefore \(h\le h_0\) and \(|p|\le e\le K_0/A^3\). The unit Wronskian and \({\cal E}\le2\) give \(Y\ge Y_0\). The DBI derivative obeys \(1-2V'/Q_*^2\le d_Q=(Q_*-1)(2\mu^2/(\sqrt{\lambda_D}Y_0))^2/Q_*\). Using \(dT=d\ln A/h\le A^2d\ln A\) separately on the four terms of \(\Delta\) yields
\[
 \int_L^B |\Delta|\,dT\le
 {3\over 8L^2}+{9\epsilon K_0\over4L}+{9\ell B^2\over8}+{d_Q B^2\over2}.
\]
The code applies this to \(L=2,B=A_{1100}\). At the late endpoint \(E/I\le1.001\) implies \({\cal E}(B)\le1.001Q_*(1+1.5h_B)^2\). Integrating the bound backwards gives \({\cal E}(2)\le1.01811\) for the turnaround mass and \(1.01095\) for the cosmic mass, and bounds \({\cal E}\) by the same values throughout the interval. Both are strictly below two, closing the bootstrap. The table uses this estimate for \(e(2)\). The inequality also excludes every mass between the turnaround upper mass and \(10^{-21}\) eV on each footing by bounding all constants at their adverse interval endpoints. The zero of the displayed pointwise lower bound minus 0.067 occurs near \(1.400\times10^{-21}\) eV. It is a crossing of a conservative necessary bound, not the optimal mass from varying all initial data.

For the forward bounds use \(L=40,B=A_{100}\) and \({\cal E}(40)=\cosh(2r)\). The same integral bounds \(\mathrm{arcosh}{\cal E}\le S=2r+\int|\Delta|dT\). The late pressure follows from \(P\) in the variables \((U,U')\), \(|\mathrm{Re}(U^*U')|\le\sinh S\), \(\big||U'|^2-|U|^2\big|/2\le\sinh S\), \(0\le Q_*^2Y/2-V\le K_{\max}\), and \(e A^3\ge1/Q_*\). The script evaluates these bounds at the adverse endpoints of the redshift interval. No dust averaging is imposed at recombination.

## Checks and reproduction

The Cartesian integration conserves the normalized charge within \(8.0\times10^{-9}\) on the tabulated near-circular runs. Tightening its tolerances changes the BBN excess by less than \(7\times10^{-9}\) relative. Changing the launch from \(A=40\) to 18 or 70 gives 0.02809940 and 0.02809946 at the heavy benchmark. These launches define slightly different initial conditions. A second integrator evolves \(R=|w|\) and its radial comoving momentum with charge held exactly at one, using an integrated copy of the energy-continuity equation. It replays the late-launched trajectories forward from their inferred BBN initial data. The derivations of the bounds hold for the exact equations. Numerical inputs, comparisons and root locations are given at ordinary floating-point precision.

Run `python3 -B background.py /tmp/charged-wave-background.json` in this directory. The script stores both footings separately, full sampled histories for the baseline trajectories, phase scans, explicit initial data, convergence checks and input hashes. The test follows the wave proposal at revision `76e5855dc8` and the two unchanged F1A footings. [Code](background.py) · [Output](results.json) · [Native physical inputs](../../growth/results.json)
