# How far a standing charged core extends

The unchanged Form B equations admit local, regular, spherical polarized cores with positive conserved charge, positive energy and zero radial flux. Switching smoothly from such a standing clock to a tilted clock is a separate condition. At the native third-caustic circular speeds this switch fails in all 1,173 uncapped galaxy layouts if the kinetic clock charge at the transition is nonnegative and the ordinary matter obeys the strong-energy trace inequality. This includes a smooth, purely polarization-carried charge. The calculation tests a stationary realization of the adopted layout. It supplies neither its formation history nor an observed count of galaxies. [Numerical results](verification.json)

## A regular core of the unchanged action

Use geometric units, \(K=4\pi G\), the static areal metric \(-N^2dt^2+B^2dr^2+r^2d\Omega^2\), \(f=B^{-2}\), and \(A=N'/(NB)\). Write \(I=\mathcal K'(Q)\), \(p_d=\mathcal K/(2K)\), \(b=1+\gamma F'(\Pi)\), and \(d=P U_P\), with \(U_P=K W'(K|P|)\operatorname{sgn}P\). Here \(P\) is the **signed orthonormal radial component** and \(\Pi=D_iP^i\). For the native quadratic clock \(I=2\mu_K^2(Q-1)\). An aligned stationary clock has \(\tau=qt\), \(Q=q/N\), \(\lambda=0\), and total proper charge \(\rho=I/(2K)+(b\Pi+d)/Q\). Thus a nonzero timelike current can store charge with \(J^r=0\). The polarization, energy density and two principal pressures follow from [QX17 (E2–E4)](../../../../closure_2026_11_06/QX17_covariant_field_equations/RESULT.md) and [QX17D's general stiffness stress](../../../../closure_2026_11_07/QX17D_blend_field_equations/RESULT.md).

With vacuum ordinary matter, define the geometric mass \(m\) by \(f=1-2m/r-\Lambda r^2/3\). The full local radial problem on an active interval with \(\gamma F''>0\) is

\[
\begin{split}
e&=QI/(2K)-p_d+W+\Pi+\gamma F,\qquad
p_r=p_d-W+\gamma(\Pi F'-F),\qquad p_t=p_r+d,\\
m'&=Kr^2e,\qquad A=B(m/r^2+Kr p_r-\Lambda r/3),\qquad N'=NBA,\\
(r^2 P)'&=Br^2\Pi,\qquad
\Pi'=B(U_P-bA)/(\gamma F'').
\end{split}
\]

Choose \(N_c>0\), \(q/N_c>1\), and \(\Pi_c>0\) in the adopted positive quadratic part of \(F\). With finite \(\mu_K\ge0\), \(e_c,\rho_c>0\). Choose \(\Pi_c\) large enough that \(A_1=K(e_c/3+p_{r,c})-\Lambda/3>0\). Regular central data then give \(m=Ke_c r^3/3+O(r^5)\), \(P=\Pi_c r/3+O(r^3)\), \(A=A_1r+O(r^3)\), \(N=N_c(1+A_1r^2/2+O(r^4))\). The force equation fixes the leading variation,

\[
\Pi=\Pi_c+\frac{K\Pi_c/3-b_cA_1}{2\gamma F''(\Pi_c)}r^2+O(r^3).
\]

For local existence, integrate the four radial equations from zero in variables \((m/r^3,P/r,N,\Pi)\). The first two integrals are bounded weighted averages of \(Ke\) and \(B\Pi\) with weights \(s^2/r^3\). Their dependence on the first two variables carries \(O(r^2)\) from \(f\) and \(W\). The \(N,\Pi\) integrals have locally Lipschitz integrands of order \(r\) and Lipschitz constants of order \(r\) in these variables. Giving the first two variables a sufficiently small fixed weight in the sup norm and then shrinking the interval makes this integral map a contraction near the center data. The angular Einstein equation follows from stress conservation, and (E3) holds identically for the standing current. The free central data are necessary, and they do not fix a caustic radius.

A dimensionless equation check in the positive quadratic stiffness range gives \(e_c=0.45\), \(p_{r,c}=0.05\), \(\rho_c=0.454545\ldots\), and \(A_1=0.196667\ldots\). Two regular-center starts a factor of ten apart agree within \(3.3\times10^{-15}\) at \(r=0.25\). The independent anisotropic hydrostatic residual is below \(1.6\times10^{-12}\). This example checks the equations locally at scaled parameter values. It does not fit a galactic charge or mass. [Replay script](check.py)

## The first smooth switch

Suppose a regular static spherical solution is aligned on an open inner interval and tilted on an adjacent open outer interval. Allow \(\tau=qt+\psi(r)\) there, \(q>0\), with local Lorentz factor \(\Gamma=q/(NQ)\). Fields have regular one-sided traces, \(Q,P,\Pi\) are continuous, the radial derivatives used below have one-sided limits, and there is no surface stress, current or central sink. Take \(A>0\) on the trace. Stationarity and regularity at the center force both the charge and Killing energy radial fluxes to vanish. Zero clock-frame energy flux then forces \(e+p_r=QI/(2K)+b\Pi=0\) wherever there is tilt, including by continuity at its inner edge. The same trace has \(Q\rho=d>0\) for nonzero polarization. The sign of \(I\) alone does not specify the sign of the total current. [Flux and stress derivation](../../mixed_stationary/RESULT.md)

If \(I_*>0\), one has \(\Pi_*=-Q_*I_* /(2K)<0\). The stiffness vanishes on the adjacent aligned side near the trace and the polarization equation there reduces to

\[
P=P_{\rm eq}(A)=\frac{A}{K(1+x)},\qquad x=A/a_0.
\]

If \(I_*=0\), \(\Pi_*=0\). For the adopted smooth blend, \(F'=O(\Pi_+^5)\) and \(F''=O(\Pi_+^4)\). When \(\Pi\) is locally Lipschitz with bounded one-sided derivative, the force \(bA+\gamma\Pi'F''/B\) differs from \(A\) by \(O(|r-r_*|^4)\). Its regular inverse gives both \(P=P_{\rm eq}\) and \(P'=P_{\rm eq}'\) on the trace. This step includes \(\mu_K=0\) and uses the smooth blend at its origin. [Adopted stiffness](../../../../action_search_2026_11_05/AC21_smooth_3d/iter_6_fast_decay/form.json)

The aligned divergence \((r^2P)'/(Br^2)\) now gives

\[
\frac{P}{Br}\left(2+\frac{1}{1+x}\frac{d\ln A}{d\ln r}\right)
=-\frac{QI}{2K}.
\]

The logarithmic slope must lie below \(-2(1+x)\) for \(I>0\), with equality at \(I=0\). A steep enough slope is kinematically possible. In a Schwarzschild–de Sitter metric the check script finds the left slope residual \(d\ln A/d\ln r+2(1+x)\) changes from positive to negative as the static radius is approached from inside. That metric example tests the sign and imposes no backreacting polarization.

Gravity supplies a second, local constraint. Let \(S_b=e_b+p_{r,b}+2p_{t,b}\). The static lapse equation is \(D^2N/N=A'/B+2A/(Br)+A^2=K(S_b+e+p_r+2p_t)-\Lambda\). At the switch \(e=W-p_d,\ p_r=-e,\ p_t=d-e\), and the native logarithmic potential gives \(K(d-W)=a_0^2[x-\ln(1+x)]\). Eliminating \(A'\) gives

\[
\boxed{\Lambda=K S_b+2Kp_d+\tfrac12 QI(1+x)^2
+A^2\left(\frac{2}{a_0Br}-1\right)
+2a_0^2[x-\ln(1+x)].}
\]

For \(S_b,p_d,I\ge0\), \(A>0\), \(a_0Br<2\), the right side is strictly positive. A zero cosmological constant excludes the switch under these local conditions. At positive \(\Lambda\) the last two terms alone give a lower bound. In SI units, use \(A=a_{\rm proper}/c^2\) and \(a_0=a_{0,\rm SI}/c^2\) in this identity, with radii and \(\Lambda^{-1/2}\) in the same length units.

## Native circular-speed test

At a static spherical timelike circular orbit, \(0<w=v_c^2/c^2=rN'/N<1\) and \(A=w/(Br)\). Write \(L_g\) for the last two terms in the box. Substituting \(x=w/(a_0Br)\) yields an inequality for **every** \(B>0\),

\[
\frac{L_g}{a_0^2}=\frac{2x^3}{w}-\int_0^x\frac{2s^2}{1+s}\,ds
>2x^3(1/w-1/3)>0.
\]

Consequently \(\Lambda>K S_b\) and \(B^3>2w^2(1-w/3)/(a_0r^3\Lambda)\) are necessary for the switch. With \(\Lambda=0\) it is impossible for any such circular orbit and any \(B>0\). With native positive \(\Lambda\), the weakest necessary lower bound on \(B\) from the circular speed alone is 4.3003 canonical and 4.2749 alternate at zero redshift. Both are incompatible with a weak radial metric.

For the actual speed test, \(L_g\) decreases with \(B\) in the domain \(a_0Br<2\), and we evaluate it at the generous weak-field upper bound \(B=1.01\). Use the native speed level \(w=GM_{\rm layout}(R_3)/(R_3c^2)\) and the corresponding acceleration calibration. No slope, positive tilted interval of prescribed width, cold density template, boundary charge normalization or halo concentration is needed for the geometric inequality. The model supplies the input speed and radius. The replay constructs the sample directly from the native halo generator and retains cells where the law mass lies below the available cold budget at the third radius and reaches it by turnaround. This reproduces the 1,173 cells in the independent TFD inventory. [Native XJ1 generator](../../../../closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface/xj1_lib2.py) · [Sample reconstruction](check.py)

The table gives the **minimum** ratio of these metric terms to native \(\Lambda=1.0393273965\times10^{-13}\ {\rm kpc}^{-2}\) separately on each footing. Parentheses additionally include \(K e_b=G M_b'/(c^2 r^2)\) from the native diffuse component, treating its gravitational rest density as the energy source and taking nonnegative ordinary pressures. Metric-only uses just \(S_b\ge0\).

| Redshift | Canonical count | Canonical minimum | Alternate count | Alternate minimum |
|---|---:|---:|---:|---:|
| 0 | 191 | 77.18 (145.75) | 196 | 75.82 (144.34) |
| 2.2 | 151 | 4,213.75 (5,870.75) | 161 | 4,055.90 (5,711.06) |
| 3 | 129 | 15,038.63 (19,086.69) | 139 | 14,390.93 (18,439.27) |
| 4.4 | 98 | 156,776.30 (183,929.26) | 108 | 151,612.39 (178,765.97) |

The density inequality gives a separate exclusion for arbitrary \(B>0\) if the native diffuse component is fixed as the ordinary gravitating source, \(M_b'=4\pi r^2 e_b/c^2\), with nonnegative ordinary pressures. At zero redshift \(K e_b/\Lambda\) alone is at least 59.8853 canonical and 59.6045 alternate. The other three redshifts have larger minima on both footings. A specification in terms of total proper rest mass instead requires a volume factor \(B\) when converted to local density. The speed-only bound is independent of this density assignment.

Thus no listed \(R_3\) can be this smooth stationary switch under the stated conditions. The exact branch distinction matters for \(I_*<0\). At an aligned inner trace \(q=N_*Q_*\), so \(Q(r)\le q/N(r)\le Q_*\) wherever \(N(r)\ge N_*\) outside it. For the massive native quadratic clock or the positive-slope D0 response, \(I_*\le0\) then prevents later positive kinetic charge while this lapse condition holds. A tilted exterior with negative kinetic charge and positive total polarization charge remains a separate possibility. Time dependence, a nonspherical transition, an everywhere-aligned exterior, a nonclassical surface layer, or a different metric/ordinary stress changes this question. Global continuation, dynamical stability of the standing core, capture, and selection of the third caustic remain open.

The construction uses baseline `76e5855dc8`. The [independent all-gates inventory](https://github.com/carlzimmerman/zimmerman-formula/blob/61005c16df355d8b4f1504c3cb51e451c592ca0f/closure_2026_12_03/ARA3_action_search_all_gates/formB_full_gates/TABLE.md) and [Gaia closure statement](https://github.com/carlzimmerman/zimmerman-formula/blob/c512ceb1cb1c557b1b409c6c5110295004a19203/closure_2026_12_02/CLOSURE_STATEMENT_GAIA_DR4_2026-12-02.md) address different tests. This exploratory calculation assigns no new observational label. Reproduce with `python3 -B check.py` in this directory.

Eight local interface implications compile in Lean. The negative checks reverse the sign of the flux and enlarge the permitted circular speed. The local field equations and the identified model densities are hypotheses of the formal results. [Lean statements](StandingFlux.lean) · [Reproduction](verify_standing.py) · [Compiler output](lean_transcript.txt)
