# The even polarization response is retarded on the frozen patch

A smooth conserved stress perturbation switched on in a bounded region produces **no instantaneous signal** in the linearized tidal curvature, frame twist, or polarization divergence of the strict Maxwell completion. This holds for every wavevector direction on the constant-coefficient principal patches covered by the parent energy bounds. One can solve the sourced problem in a temporal coordinate gauge with a spatially local polynomial operator. Its retarded Green matrix has support inside the metric future light cone, including when the two even wave families mix. An explicit compact source excites both compression poles. [Strict action and finite parameter range](../RESULT.md) · [Symbol and source checks](check.py) · [Numerical and exact outputs](results.json)

## Retain the fields that a spatial projection removes

Take Minkowski metric, fixed future background frame, and constant normalized polarization \(U=\sqrt M\,p\). All coefficients, including the local divergence curvature \(g=\Gamma F_\theta''/\beta\), are frozen at the cell in question. An active galaxy edge freezes \(g=0.05\). A strictly uniform zero-divergence background of the modified action instead gives \(g=5\times10^{-6}\). The support proof covers both. It applies to the homogeneous two-derivative tangent operator. A uniform nonzero polarization with a potential force need not be an exact solution of the entire gravitating action.

Use a real principal covector \((\tau,k_i)\), with \(\partial\) represented by \(i(\tau,k)\). The perturbations are lapse \(n\), shift \(N_i\), spatial metric \(h_{ij}\), covariant frame tilt \(v_i\), and normalized symmetric-triad polarization \(Q_i\). Write \(h=\operatorname{tr}h_{ij}\) and \((hU)_i=h_{ij}U_j\). The following are local linear symbols:
\[
\begin{aligned}
 K_{ij}&=(\tau h_{ij}-k_iN_j-k_jN_i)/2,&
 a_i&=\tau v_i+k_i n,&\Theta&=k\cdot(v-N)+\tau h/2,\\
 V_i&=\tau Q_i+[(U\cdot k)N_i-k_i(U\cdot N)]/2,&
 d&=k\cdot Q-k\cdot hU/2+(k\cdot U)h/2,\\
 b&=Q+hU/2,& E&=\tau b+k[U\cdot(v-N)] .
\end{aligned}
\]
Thus \(i d=\sqrt M\,\delta\Pi\). In curvature units the quadratic principal action is
\[
 K_{ij}K_{ij}-(\operatorname{tr}K)^2+L_R+
 H|a|^2-c_2\Theta^2-c_1|k\times v|^2+|V|^2-gd^2
 +j(|E|^2-|k\times b|^2),
\]
where
\[
 L_R=|k|^2(h^2-h_{ij}h_{ij})/4+|h k|^2/2
 -(k\cdot h k)h/2+n(|k|^2h-k\cdot h k).
\]
Here \(c_1=c_2=H=10^{-8}\) and \(j=0.1\). This expression includes longitudinal tilt, spatial metric shear and both parts of the polarization curl operator. Setting **only** \(n=N_i=0\) gives a spatially local \(12\times12\) temporal-gauge symbol \(P_T(\tau,k)\), with six metric, three frame and three polarization variables. There is no inverse spatial derivative at this stage.

## The determinant and the support theorem

1. **The time slice is noncharacteristic.** At \(k=0\), complete the polarization square at unit temporal covector. It is \((1+j)|Q+jhU/[2(1+j)]|^2\). The remaining metric form is \([h_{ij}h_{ij}-(1+c_2)h^2+j|hU|^2/(1+j)]/4\), and the frame form is \(H|v|^2\). The metric form is strictly positive on the five-dimensional traceless subspace and negative on \(h_{ij}=\delta_{ij}\) because \(-6-9c_2+j|U|^2/(1+j)<0\) on these patches. Its inertia is therefore five positive and one negative, with no kernel. The temporal trace has the usual unreduced gravitational sign; the eight physical modes obey the positive parent energy estimate. Consequently \(D=\det P_T\) is a homogeneous degree-24 polynomial in \((\tau,k)\) with a nonzero constant coefficient of \(\tau^{24}\).

2. **Every nonzero-frequency root is physical.** For a coordinate generator \((b_0,b_i)\), the infinitesimal gauge directions are
\[
 \delta n=-\tau b_0,\quad \delta N=\tau b+kb_0,\quad
 \delta h_{ij}=k_i b_j+k_j b_i,\quad \delta v=kb_0,\quad
 \delta Q=[k(U\cdot b)-(U\cdot k)b]/2.
\]
The full 16-variable action annihilates these directions, also for complex \(\tau\). For real \(k\ne0\), the spatial slice used in the [parent proof](../RESULT.md) fixes three spatial coordinates using metric shear and one time coordinate using \(v_L\). The temporal slice fixes all four using \((n,N)\) when \(\tau\ne0\). Each is a complement to the same four gauge directions. Changing complements is a nonsingular congruence. On the spatial slice the remaining lapse and the three shifts are invertible auxiliary constraints, so its singularities are exactly the roots of the eight-field physical pencil. The positive physical kinetic and spatial forms give real semisimple speeds, with \(|\tau|\le |k|\) by the parent time-cone bound. The argument holds at complex frequencies and therefore excludes nonreal roots of \(D\). On the real unit wavevector sphere the ratio of the two 12-field determinants is proportional to \(\tau^8\): the determinant pairing the four gauge directions with the temporal coordinate conditions is proportional to \(\tau^4\), and the spatial coordinate fixing depends only on \(k\). Zero-frequency temporal-gauge roots are allowed by hyperbolicity. In the bases below the factor is \(\tau^8/64\) at the three tested directions. At \(k=0\) the pure-time calculation handles the remaining case.

3. **The local Green matrix is retarded.** These two facts establish hyperbolicity of the real homogeneous polynomial \(D\) with respect to \((1,0)\). The future metric-timelike covector cone \(\tau>|k|\) is connected, contains this covector and has no root, so it lies in the future hyperbolicity cone of \(D\). By the scalar constant-coefficient support theorem its retarded fundamental solution \(E_D\) has support in the dual cone, which lies in the metric causal future. The matrix identity \(P_T\operatorname{adj}P_T=D I\) now gives the retarded matrix \(G_T=\operatorname{adj}P_T(D_x)E_D\), with the consistent Fourier convention. The adjugate is a matrix of local differential operators; it cannot enlarge support. This argument does not require the temporal-gauge zero roots to be simple. [Atiyah, Bott and Gårding, *Lacunas for hyperbolic differential operators with constant coefficients I*, Theorem 4.1, pp. 142–143](https://www.its.caltech.edu/~matilde/HypPDEAtiyahBottGarding.pdf#page=34)

4. **The retarded solution obeys the discarded constraints.** Minimal matter couples through \(-nT^{00}+N_iT^{0i}+h_{ij}T^{ij}/2\). Gauge variation vanishes when \(\partial_\mu T^{\mu\nu}=0\). Write the residuals as variations of the full action minus the source. Once the spatial metric, frame and polarization residuals vanish, the four identities from the generators above give \(\partial_t R_{N_i}=0\), then \(-\partial_t R_n+\partial_iR_{N_i}=0\), up to a common integration-by-parts sign. With fields and source zero in the past these residuals vanish everywhere. For the whole-space retarded solution with no incoming or pre-existing free waves,
\[
 \operatorname{supp} O \ \subseteq\ \operatorname{supp}(T)+\{(t,x):t\ge |x|\}
\]
for every local linear observable formed from the perturbations and their derivatives. Examples include \(R^{(1)}_{0i0j}=-\partial_t^2h_{ij}/2\) in temporal gauge, \(\delta\Pi\), and the polarization exterior derivative when its constant background value vanishes. Computing an instantaneous projection in spatial gauge does not alter these supports.

## Explicit sourced even response

Choose a smooth compactly supported scalar \(f(t,x)\) vanishing for \(t<0\), and set
\[
 T^{\mu\nu}=(\eta^{\mu\nu}\Box-\partial^\mu\partial^\nu)f .
\]
This stress is identically conserved and even in the plane containing \(k,U\). Its Fourier components multiplying \(\widehat f\) are \(|k|^2,-\tau k_i,k_i k_j+(\tau^2-|k|^2)\delta_{ij}\) for \(00,0i,ij\) respectively. Its total perturbed energy is zero. It can represent a change between two prescribed conserved stress histories with positive energy: add the same static smooth dust density, positive on the pulse support, to both histories and take a sufficiently small perturbation. Their gravitational difference has past-zero data. This construction specifies an external conserved stress and its support; no fluid equation of state is needed for the Green identity.

For \(k\parallel U\), write \(h_{xx}=h_{yy}=r\), \(h_{zz}=s\). Let \(v,Q\) denote the longitudinal frame and polarization perturbations. Suppressing \(\widehat f\), the source in the temporal basis \((r,s,v,Q)\) is \((\tau^2-k^2,\tau^2/2,0,0)\). Use the normalized transfer convention \(P_T X=J\); the physical coupling multiplies the whole response by one common constant. The gauge-invariant compression is \(i k(Q+Ur)=\sqrt M\,\delta\Pi\). For an illustrative cell \(|U|=10^{-9}\), \(g=0.05\), its transfer is \(ik\,N/D_4\) times \(\widehat f\), where the coefficient display is rounded,
\[
\begin{aligned}
 N&=-9.5454544023\times10^{-10}\,\tau^4
       +1.0454545189\times10^{-9}\,k^2\tau^2,\\
 D_4&=\tau^4-1.04545452545\,k^2\tau^2+0.0454545445450\,k^4.
\end{aligned}
\]
The exact polynomials are coprime. The pole speeds are **0.2132007164c and 0.9999999900c**. Both source residues are nonzero, and the temporal gauge powers cancel. The two real poles give retarded waves and the polynomial contact term acts at the source. This explicit single-direction calculation tests the source overlap; the determinant argument provides the support bound in all directions. [Exact rational transfer](results.json)

Running `python3 -B check.py` replays the four full gauge identities, source conservation, the temporal/spatial determinant identity and the four discarded constraints at 15 real or complex covectors in three directions. A separate assembly of the unprojected symbol recovers the earlier spatial Schur complement to \(8.9\times10^{-16}\) at nine points. The on-axis sourced numerator and denominator are evaluated symbolically over the rationals. The calculation establishes causal support for the constant homogeneous principal propagator with the stated boundary conditions. Lower-derivative effects on a genuine nonuniform galactic solution, nonlinear evolution and a finite-source radiation rate require further analysis.
