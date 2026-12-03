# How much must the D0 vacuum frequency move?

An isolated galactic standing wave in a globally shallow, 1000 km/s well can span a frequency contrast of at most **5.56330 parts per million** from vacuum to its peak. Native D0 needs 175.620 ppm on the canonical footing and 175.549 ppm on the alternate footing just to reach today's cosmic mean. A rescaling, an additive cosmological constant, and a healthy change in the two-derivative radial stiffness all leave the obstruction in place. Keeping the entire algebraic energy at and above the present cosmic mean still allows a change of constitutive law below the mean. One explicit choice reduces the saturation threshold to **674.32 / 674.19 km/s** and supports an isolated heavy scalar on a prescribed metric. That metric's exterior monopole is equivalent to only 854 solar masses. A self-gravitating galaxy remains unestablished. [Calculation](check.py) · [Numerical results](results.json)

## The sharp frequency budget

Use the physical charge normalization of the two input calibrations. In units with \(c=\hbar=1\), the native circular branch is

\[
 x=I/(2\mu^2),\quad h=\sqrt{1+\lambda x^2},\quad
 E_D=I+2\mu^2(h-1)/\lambda,\quad q_D=E_D'=1+x/h.
\]

For a replacement energy \(E\) write \(q=E'\), \(Y=I/q\) and \(V(Y(I))=E-Iq/2\). If \(q-Iq_I>0\), then \(2V_Y=q^2\) and \(V_{YY}=q^3q_I/(q-Iq_I)\). Thus increasing \(q(I)\) with this inequality gives a strictly convex amplitude potential. These are algebraic on-branch identities. On a harmonic the actual Noether charge density is \(YQ[1+\alpha F'(Q^2/q^2-1)]\), where \(Q=\Omega/N\). [Native energy and potential](../../../covariant/RESULT.md) · [F1A physical density](../../../../../../closure_2026_11_07/F1A_primary_cmb_audit/f1a.json) · [KR1 parameters](../../../../../../closure_2026_11_08/KR1_running_k_mass/kr1.json)

For a regular finite-energy vacuum tail, the frequency at infinity satisfies \(|\Omega|\le q_v=q(0)\), since the linearized vacuum mass is \(m q_v\). The native tail argument applies when \(q(Y)-q_v=O(Y)\). The amplitude force factors as \(D=(Q^2-q^2)\mathcal B\) with \(\mathcal B>0\) on both the native and modified branches below. At the greatest \(|f|\) a positive elliptic radial stiffness implies \(D\ge0\). Monotonicity gives the following necessary bound to reach any amplitude \(Y_*\), with \(q_*=q(Y_*)\):

\[
 \frac{q_*}{q_v}\le\frac{1}{N_{\min}}=\frac{1}{\sqrt{1-v_{\max}^2/c^2}},\qquad
 v_{\max}\ge c\sqrt{1-(q_v/q_*)^2}.
\]

Here \(v_{\max}\) caps escape to infinity **everywhere** in the solution. A single exterior escape measurement does not impose this bound on the center. For the original fitted model a separate shell comparison covers shallow exteriors around arbitrarily deep centers. [Standing-wave derivation and shell comparison](../RESULT.md)

| Both fits use their own present-day \(I_0\) | Canonical | Alternate |
|---|---:|---:|
| \(q_D(I_0)\) | 1.000175619830 | 1.000175549079 |
| Native minimum escape to reach \(Y_0=I_0/q_D(I_0)\) | 5617.79 km/s | 5616.66 km/s |
| Required increase in \(q_v\) above 1 at 1000 km/s, keeping \(q_D(I_0)\) | 170.056 ppm | 169.985 ppm |
| \(E_D(I_0)/I_0\) | 1.000174105017 | 1.000174034876 |
| Convex lower floor on escape to reach \(Y_0\) | 521.77 km/s | 521.66 km/s |
| Convex lower floor to reach saturated frequency | 522.91 km/s | 522.81 km/s |

A common multiplicative rescaling of frequencies leaves the ratio unchanged. An additive constant in \(V\) leaves \(V_Y\) unchanged and shifts the stress by vacuum energy. Adding a constant per charge, \(E\mapsto E+\Delta I\), gives \(q\mapsto q+\Delta\). It takes \(\Delta\ge30.568/30.555\) to meet the ceiling while the calibrated energy per unit charge is near one. A mass-squared addition \(V\mapsto V+dY/2\) changes \(q(Y)^2\) by \(d\). Flattening the contrast **at the original amplitude** \(Y_0\) requires \(d\ge30.570/30.558\). At the original charge instead, the modified rate is \(Q=\sqrt{1+d}/N_{\min}\) at threshold. Solve \(uQ=q_D(uI_0)\) and \(q_D(uI_0)^2-1=(1+d)(N_{\min}^{-2}-1)\). The required shifts are still \(d=30.534/30.521\). The circular charge-amplitude map changes, and the high-density branch frequency and energy fail their calibration.

A regular radial gradient term \(-Z(Y)|\nabla f|^2/(2m^2)\), with smooth finite \(Z>0\), gives \(Z\Delta f\) at an amplitude extremum. The terms proportional to \(|\nabla f|^2\) vanish there. The vacuum continuum threshold is unchanged. For a constant \(Z\) the native shell exponent scales as \(m/\sqrt Z\). Even relaxing the weakest archived exterior-only mass ceiling near \(4.08\times10^{-24}\) eV up to \(10^{-20}\) eV would require \(Z\gtrsim6.0\times10^6\); the globally shallow maximum principle would still apply. This argument covers ordinary positive local two-derivative radial stiffness. Higher derivative and curvature-coupled field equations require their own principal-part and boundary analysis.

## Which susceptibility fixes the contrast?

For any differentiable circular energy with \(E(0)=0\), \(q_I>0\), \(u=I/I_0\), and \(g(u)=dq/du\), one has

\[
 q(1)-q_v=\int_0^1g(u)\,du,\qquad
 \frac{P_0}{I_0}=q(1)-\frac{E(I_0)}{I_0}=\int_0^1 u g(u)\,du .
\]

In these two equations \(q(1)\) means the value at \(u=1\). A fixed susceptibility **throughout** \(0<I<I_0\) fixes the unweighted integral and therefore fixes the contrast once the cosmic endpoint is prescribed. Endpoint susceptibilities and the fitted energy fix only the weighted moment. In particular \(q_v<E(I_0)/I_0\), giving the escape floors above, attainable as infima of increasingly concentrated susceptibility near the upper endpoint. Bounds from agreement to some *below-cosmic* density are a separate input. The calibrated homogeneous algebraic orbit for \(z\ge0\) has \(I=I_0a^{-3}\ge I_0\).

Here is a reproducible finite-regularity splice. Set \(g_n=dq_D/du\), \(\varepsilon=10^{-8}\) and define the clamped step \(S(s)=s^4(35-84s+70s^2-20s^3)\) on \([0,1]\), with respective exterior values zero and one. Set

\[
 w=1-S[(u-\varepsilon)/\varepsilon]+S[(u-.75)/.125],\qquad
 g_b=[10^{-6}+(1-10^{-6})w]g_n .
\]

Add \(A B(u)\) to \(g_b\), with \(B=630s^4(1-s)^4/.2\) on \(s=(u-.5)/.2\in[0,1]\) and zero elsewhere. Its integral is one and its first moment is 0.6. The positive amplitude \(A=[P_0/I_0-\int_0^1u g_b\,du]/0.6\) is \(2.51955/2.51854\times10^{-6}\). Set \(q_v=q_D(I_0)-\int_0^1g\,du\), \(q=q_v+\int_0^u g\,du\) and integrate once more from zero for \(E\). The resulting \(C^3\) susceptibility agrees with the native susceptibility near zero and for \(u\ge0.875\). The two moment conditions give **exact equality of both \(E\) and \(q\) for every \(u\ge0.875\)**. Energy, pressure, and their algebraic derivatives at positive cosmological redshifts and at galactic overdensities agree. A void, future homogeneous history or a nonequilibrium trajectory entering modified amplitudes can differ.

This construction gives \(q_v=1.000173096356/1.000173026621\), hence the 674 km/s saturation thresholds. It changes the physical vacuum mass by 173 ppm at fixed bare \(m\). It preserves the native \(dq/dI\) at the vacuum, but \(dq/dY=q_v(dq/dI)\) there. Insisting on both native derivatives at zero fixes \(q_v\) itself. The bound \(ug\le1/\sqrt\lambda+630A/(256\times0.2)\) proves \(0\le e=ug/(q-ug)<0.000207\); thus the map to \(Y\) is regular and the positive force factor \(0.9499<\mathcal B<1.0501\) follows from the original even-action formula. The survival of the algebraic D0 branch does not supply a time-dependent cosmological solution.

## A bound scalar on a prescribed metric

There is an isolated solution of the modified scalar equation; satisfying the inequality alone would not demonstrate this. Use isotropic coordinates
\(ds^2=-N^2dt^2+N^{-2}(dr^2+r^2d\Omega_2^2)\),
a frame at rest, and the nodeless profile \(f=\sqrt{Y_c}\,\mathrm{sech}(r/L)\), with \(Y_c=10^5I_0/q_D(10^5I_0)\), \(L=10\) kpc, \(m=10^{-20}\) eV. The exact stationary amplitude equation is \(\Delta f+m^2 N^{-2}D f=0\). Set \(y=r/L\), \(d=(mL)^{-2}=4.08952\times10^{-15}\), \(\Omega^2=q_v^2-d\). The scalar equation and lapse are then

\[
 \ell(y)=-L^2\Delta f/f=2\,\mathrm{sech}^2 y-1+2\tanh(y)/y,\qquad
 \frac{q^2+dt}{\Omega^2}\mathcal B(Y,Q)t=\ell(y),\quad Q^2=q^2+dt,\quad N=\Omega/Q .
\]

Since \(-1\le\ell\le3\), the residual changes sign between \(t=-4\) and \(4\). On this short interval its derivative is greater than 0.9. Indeed \(|s|=|dt/q^2|<2\times10^{-14}\) and \(|\partial_s\mathcal B|<0.2\), directly from \(\alpha(1+Y_s/Y)\le0.05\), \(e<0.000207\) and the standing-wave factorization. The implicit root is unique, regular at the center, and tends to \(t=-1\) at infinity. The metric is asymptotically flat and the scalar has positive finite total charge, finite energy and an exponentially decaying tail. The uniform maximal escape is bounded by \(c\sqrt{1-\Omega^2/(q_s^2+4d)}\), respectively 674.323131 and 674.187294 km/s. A five-point independent check of the scaled radial Laplacian agrees to \(2.4\times10^{-10}\).

The inverse construction prescribes gravity. In fact \(\ell=-1+2L/r+o(1/r)\) gives \(1-N=dL/[(\Omega^2-d)r]+o(1/r)\), equivalent to an asymptotic mass of just **854.28 solar masses** on either footing. It cannot supply an ordinary positive-density Newtonian galaxy of the inferred depth and size. It establishes that sub-cosmic constitutive freedom evades the heavy scalar obstruction on a shallow metric. Simultaneously solving for the metric, polarization and ordinary matter, reproducing measured circular speeds, and setting a physical outer halo stock remain open.

Run `python3 -B check.py` in this directory to regenerate the [stored values](results.json).
