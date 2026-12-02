# A Cartesian wave coupled to an independent polarization frame

A unit-vector frame supplies a local polarization equation even where the wave vanishes. A concrete coupling recovers the native linear dust–polarization response at frequencies below a calculable gap. The positive rotating condensate has positive quadratic matter energy on a prescribed Minkowski metric, and the two wave fronts propagate on the metric light cone. Three limitations are explicit. At today's cosmic mean the gap is only $0.629H_0$. On an exact oppositely rotating matter solution a transverse tilt grows exponentially. In empty Einstein gravity the unit frame has a degenerate scalar sector. These results give a local construction on the positive branch and two counterexamples to unrestricted frame stability.

This is an exploratory modification referenced to revision `76e5855dc8`. No galaxy, third boundary, global-in-time smooth frame, or expansion-era perturbation result follows from the construction. The earlier phase-only obstruction concerned extending the unchanged native equations using the wave field alone. Here a unit timelike vector is additional initial data. It may have vorticity. This report varies that vector independently throughout. Substitution of a normalized khronon gradient *before* variation gives a different constrained theory with no independent transverse tilt. [Earlier obstruction](../covariant/RESULT.md)

## Covariant action, normalization and local field equations

Use signature $(-+++)$, $K=4\pi G$, $c=1$, and $z=(x,y)$ for the two real Cartesian components of the complex scalar. Define $Y=x^2+y^2$, $J_a=(x\partial_a y-y\partial_a x)/m$, $h^{ab}=g^{ab}+u^a u^b$, $a^a=u^b\nabla_bu^a$, $p^2=h_{ab}P^aP^b$ and $\Pi=\nabla_aP^a-P_a a^a$. On the constraints $u^2=-1$, $uP=0$, the last expression is the projected divergence. Write $\mathcal W(p)=W(Kp)$, with $\mathcal W'(p)=Kp+O(p^2)$. The stiffness $\Gamma F(\Pi)$ has $F'(0)=F''(0)=0$ for the archive's smooth $\Pi^6$ member. The one-sided unsmoothed square has no two-sided Hessian at zero. [Native smooth stiffness](../../../../action_search_2026_11_05/AC21_smooth_3d/README.md)

The physical scalar equals the previously normalized scalar divided by $\sqrt{2K}$. Thus $\bar Y=2KY$, $\bar I=2KI$, and $V(Y)=\bar V(2KY)/(2K)$, where bars indicate the archive's D0 normalization. Set $q_*(Y)=\sqrt{2V'(Y)}$ and use the positive D0 potential without changing it. On circular equilibrium $I=Yq_*$. Our explicit coupling uses $Y_s=2\mu^2/(2K\sqrt\lambda)$, the D0 transition density coordinate, and $\beta(Y)=1/[q_*^2(Y)(Y+Y_s)]$. In barred variables $\bar\beta=\beta/(2K)$. This functional form is an action choice. It introduces no new fitted density or coupling scale. The wave mass $m$ remains independent. [D0 potential and inverse mapping](../covariant/RESULT.md)

$$
\begin{aligned}
\mathcal L_w&=-\partial_a z\cdot\partial^a z/(2m^2)-V(Y)
 +\tfrac12\beta(Y)\{(u^aJ_a+Yq_*)^2-h^{ab}J_aJ_b\},\\
\mathcal L_d&=\mathcal L_w+P_a a^a-\mathcal W(p)-\Gamma F(\Pi)
       +\ell\,u^aP_a+\tfrac12\lambda_u(u^2+1),\\
S&=\int\sqrt{-g}\,[(R-2\Lambda)/(4K)+\mathcal L_d]+S_{\rm ordinary}.
\end{aligned}
$$

The paired terms reduce exactly to $\beta[-J^2+2Yq_* u^aJ_a+Y^2q_*^2]/2$. To display the equations, let $l_A=(-y,x)$, $G_{AB}=\delta_{AB}+\beta l_A l_B$, $C_A=\beta Yq_*l_A/m$, $U=V-\beta Y^2q_*^2/2$ and $B=1+\Gamma F'(\Pi)$. Commas on $G,C,U$ denote derivatives with respect to $z^A$. Independent variations of $z^A,P^a,u^a$ give

$$
\begin{aligned}
0={}&\nabla_a(G_{AB}\partial^a z^B)/m^2
 -G_{BC,A}\partial_bz^B\partial^bz^C/(2m^2)-U_{,A}\\
 &+(C_{B,A}-C_{A,B})u^a\partial_a z^B-C_A\nabla_a u^a,\\
0={}&B a_a+\Gamma\nabla_a F'-\mathcal W'(p)P_a/p+\ell u_a,\\
0={}&B P_b\nabla_a u^b-\nabla_b(B u^bP_a)+\beta Yq_*J_a+\ell P_a+\lambda_u u_a .
\end{aligned}
$$

The multiplier equations impose the two constraints. The polarization force at $p=0$ is defined by continuity. No wave direction or normalized current occurs in these equations. At a node $G$ is the identity, $C_A=0$, and the vector equation still varies the frame. Its evolution and the choice of its initial data are consequential even there.

The exact wave charge, with the sign convention $z=f(\cos m\tau,-\sin m\tau)$, is
$$j^a=(1+\beta Y)J^a-\delta q_* u^a,\qquad \delta=\beta Y^2,\qquad \nabla_a j^a=0.$$
The normalization gives $j^0=Yq_*$ on the positive resting condensate. Off this orbit the homogeneous charge in proper time is $I=(Y+\delta)\dot\tau-\delta q_*$. Its fixed-charge energy is
$$e_I=\dot f^2/(2m^2)+(I+\delta q_*)^2/[2(Y+\delta)]+U.$$
The expression using $I$ as a variable applies for $Y>0$. The Cartesian action remains defined at zero. At a prescribed rest frame, the unconstrained wave Hamiltonian has a positive target metric and potential $U\ge Y/2-Y^2/[2(Y+Y_s)]\ge0$, using $V\ge Y/2$. The tempting constant $\beta=1/Y_s$ gives $U\to-\infty$ across static trial amplitudes of unrestricted charge. This is why the bounded coupling was used.

Holding $u^a,P^a$ contravariant in the Hilbert variation gives $G^{ab}_{\rm Einstein}+\Lambda g^{ab}=2K(T^{ab}+T_{\rm ordinary}^{ab})$, where
$$
\begin{aligned}
T^{ab}={}&g^{ab}[\mathcal L_d+\Gamma\nabla_c(F'P^c)]
  +G_{AB}\partial^az^A\partial^bz^B/m^2
  +2B P^{(a}a^{b)}-\mathcal W'(p)P^aP^b/p\\
 &+2\ell u^{(a}P^{b)}+\lambda_u u^au^b
 -2\nabla_c(Bu^c u^{(a}P^{b)})+\nabla_c(BP^c u^a u^b).
\end{aligned}
$$
Here the constraints can be applied after variation. In particular $\delta(P\cdot a)$ includes $P_cu^au^b\delta\Gamma^c_{ab}$, and $\delta(\nabla_aP^a)$ includes $P^a\delta\Gamma^b_{ba}$. These produce the divergence terms. On the positive circular rest solution $\lambda_u=-\delta q_*^2$ cancels the extra scalar kinetic contribution to the background stress, as also follows from the homogeneous energy. Linear polarization contributes $+\nabla\cdot P$ to $T^{00}$ about that point.

## The charged modes and the frequency window

A constant-radius circular solution in prescribed Minkowski space has $f>0$, $Q=\dot\tau=q_*(Y)$, $u=(1,0)$ and $P=0$. Its finite density would curve a dynamical metric. It serves here as an exact stationary matter solution and a local rest calculation. Put $s=\delta f$, $\chi=\delta\tau$, $v_i=u_i$ to first order, $D=\delta Q^2$, $\mathcal V=V''-\delta(q_*')^2$, $g=2f(Q-\delta q_*')$, and $q_*'=V''/Q$. Up to boundary terms its exact quadratic matter Lagrangian is
$$
\mathcal L_2=(\dot s^2-|\nabla s|^2)/(2m^2)-2Y\mathcal V s^2
 +g s\dot\chi +(Y+\delta)\dot\chi^2/2-Y|\nabla\chi|^2/2
 -D|v+\nabla\chi/Q|^2/2+P\cdot\dot v-KP^2/2-\Gamma F''(0)(\nabla\cdot P)^2/2 .
$$

Eliminating $P$ adds $|\dot v|^2/(2A)$, with $A_T=K$ and $A_L=K+\Gamma F''(0)k^2$. For the smooth native member $A_T=A_L=K$. The quadratic conserved energy is the sum of positive kinetic and stiffness terms at $k>0$ when $\mathcal V>0$. The term $g s\dot\chi$ shifts the canonical momentum and cancels from the energy. A positive Hamiltonian in a finite Fourier block makes its evolution generator similar to a real skew-symmetric matrix. Thus all frequencies are real on this positive branch. For D0 let $x=\bar I/(2\mu^2)$ and $h=\sqrt{1+\lambda x^2}$. Then
$$0\le\delta V''/Q^2 \le Y V''/Q^2=x/(h^3+\lambda x^3)<1/\sqrt\lambda.$$
This proves $\mathcal V>0$ for both archived footings at *every finite positive circular density*. At $k=0$ the constant phase is a symmetry zero mode.

Each of the two transverse tilts oscillates at $\omega_T^2=KD$. To obtain all three longitudinal frequencies put $z_\omega=\omega^2$,
$$S=(k^2-z_\omega)/m^2+4Y\mathcal V,\quad B_k=(Y+\delta)(k^2-z_\omega),\quad C_k=D-z_\omega/A_L,\quad E_k=Dk/Q.$$
The exact characteristic polynomial of the $(s,\chi,v_L)$ block is $S(B_k C_k-E_k^2)-z_\omega g^2 C_k$. In particular
$$c_{\rm IR}^2=\frac{Y}{Y+\delta+g^2/(4Y\mathcal V)}
   =\frac{YV''}{Q^2+YV''}=\frac{d\ln Q}{d\ln I}.$$
The compensating temporal square vanishes on the adiabatic tangent $\delta\dot\tau=q_*'\delta Y$. Spatial or temporal radial-field derivatives can invalidate that approximation. For example, eliminating the radial fluctuation at leading algebraic order requires $|k^2-\omega^2|\ll4m^2Y\mathcal V$.

On the smooth $A=K$ branch the two high-$k$ longitudinal wave fronts have $|\omega|/k\to1$. The remaining longitudinal frequency tends to $\sqrt{KDY/(Y+\delta)}$ and the transverse frequencies stay at $\sqrt{KD}$. Their front-speed limit is zero in the frame rest coordinates. More generally the Cartesian wave principal symbol on *every* prescribed smooth frame is $G_{AB}g^{ab}\xi_a\xi_b/m^2$, with target eigenvalues $1$ and $1+\beta Y$. Both wave cones are exactly metric, including at a node. The coupling $C_Au^a\partial_a z^A$ involves at most one derivative in the linearized wave–frame mixing. At finite $k$, dispersive phase or group speeds are distinct from the wave front speed. On the unrestricted nonlinear polarized Einstein system we have no strong-hyperbolicity result.

The simpler control $-\eta h^{ab}\partial_a z\cdot\partial_bz/(2m^2)$, $\eta>0$, supplies $D=\eta YQ^2$ and the same infrared tilt locking. Its transverse gap and positivity proof on the positive charged rest branch survive, but both Cartesian wave fronts have speed $\sqrt{1+\eta}$ relative to the physical metric. Per-component wave speeds follow directly from the principal operator $(g^{ab}+\eta h^{ab})\partial_a\partial_b$. Penalizing the projected current alone makes the phase wave front superluminal while leaving the radial one luminal. The compensated square above corrects this defect without division by $Y$. An additional nonnegative term proportional to $(u^a\partial_aY)^2$ can slow the radial wave on a resting background. We did not add one.

To compare actual polarization with the native clock, integrate $P\dot v$ by parts and eliminate the now algebraic $v$. At quadratic order $v=-\nabla\chi/Q-\dot P/D$. A weak imposed lapse $\Phi$ adds $P\cdot\nabla\Phi$ and shifts the chemical perturbation to $\dot\chi-Q\Phi$. Consequently
$$
\mathcal L_{P,\rm eff}=P\cdot(\nabla\Phi-\nabla\dot\chi/Q)-A|P|^2/2+|\dot P|^2/(2D),\qquad
(A-\omega^2/D)P=(\nabla\Phi-\nabla\dot\chi/Q).
$$
The native acceleration source has coefficient one. Finite-frequency polarization carries new inertia. Recovering the native *quadratic, low-frequency* action requires $\omega^2\ll DA$ and the radial adiabatic limit for the native pressure. This is a derivative expansion at fixed positive density. It gives neither exact equality at all frequencies nor uniform matching at zero density.

At linear order on a fixed homogeneous positive background $j^0=I+ (Y+\delta)\dot\chi+(Q-\delta q_*')\delta Y$ and $j^i=-Y\partial_i\chi+\dot P_i/Q$. Adding the identically conserved improvement $(\nabla\cdot P/Q,-\dot P/Q)$ gives the usual native infrared representation when the amplitude is adiabatic. The integrated charges agree on periodic sections or where the surface flux vanishes. Local counts inside an open surface differ by the polarization flux. Neither current creates a second independent positive halo stock.

## Tests at the limits

* **Cosmic mean.** With the archive's positive circular density today, $\Omega_{\rm lock}^2=K\delta Q^2$. Canonical and alternate give $\Omega_{\rm lock}/H_0=0.629077$ and $0.629025$. The fractional radial curvature changes are $1.3173\times10^{-8}$ and $1.3167\times10^{-8}$. The response limit does not encompass dynamics on a Hubble timescale at that density. This substitution uses the adiabatic circular background, not a solution for a finite-$m$ expanding amplitude. More generally, demanding $U(Y)\ge0$ relative to the empty state for these compensated actions implies $D\le2V(Y)\le YQ^2$ by convexity of $V$ and $V(0)=0$. Thus every member satisfying this pointwise energy condition has $\Omega_{\rm lock}/H_0\le0.631919$ at the canonical circular mean. A potential only required to be bounded below can evade this particular bound. [Cosmology inputs](../../curvature_clock/patch/result.json)
* **Opposite orientation.** For arbitrary constant phase frequency $q$, the homogeneous matter Lagrangian is $Yq^2/2-V+\delta(q-q_*)^2/2$. The radial stationarity condition factors as $(q-q_*)[(q+q_*)+\delta'(q-q_*)-2\delta q_*']=0$. There is a second exact circular solution with $q_-=[(\delta'-1)q_*+2\delta q_*']/(1+\delta')\to-q_*(0)$ at small $Y$. The frame tilt appears as $-\delta q_*q_-|v_T|^2/2$, while its kinetic coefficient remains $1/(2K)$. For our bounded coupling, put $b=Y/(Y+Y_s)$ and $e=Yq_*'/q_*<1/\sqrt\lambda$. Then $\delta'=(b/q_*^2)(2-b-2e)>0$ and $q_-/q_*=[b(2-b)/q_*^2-1]/(1+\delta')<0$. Thus $\omega_T^2=K\delta q_*q_-<0$ and $I_-<0$ on this entire second circular branch at finite positive $Y$. For example, at the amplitude corresponding to one millionth of today's canonical *positive-branch* charge, $q_-=-0.99954048$ and the actual opposite-branch charge is $-0.99977026Y$. The coupling chooses a time orientation. These are exact prescribed-metric solutions. No trajectory from a positively rotating cosmological seed to these solutions was established.
* **Einstein vacuum.** Take $z=P=0$, constant $u$, $\Lambda=0$. This is an exact gravitational solution. The quadratic Legendre term after eliminating $P$ is $+a^2/(2K)$, hence the æther acceleration coefficient relative to $R/(4K)$ is $\alpha=2$. At scalar order choose time slicing orthogonal to the longitudinal tilt, spatial metric $e^{2\zeta}\delta_{ij}$, lapse $1+n$, shift $\partial_i\sigma$. The quadratic gravity–frame action density times $4K$ is $-6\dot\zeta^2+4\dot\zeta\Delta\sigma+2|\nabla\zeta|^2+4\nabla n\cdot\nabla\zeta+\alpha|\nabla n|^2$. At $k>0$ the shift imposes $\dot\zeta=0$. The lapse gives $n=-2\zeta/\alpha$, leaving spatial coefficient $2-4/\alpha=0$. The transverse shift has only its Einstein constraint in covariant tilt variables; each transverse tilt retains $|\dot v_T|^2/(2K)$ and no restoring term. Both tensor polarizations and both massive Cartesian wave components have luminal characteristics. The scalar frame has no positive gradient energy in this vacuum; the free transverse tilt admits linear drift. The regular field variables do not establish a uniformly stable propagating frame. Finite charge on Minkowski would violate the Einstein background equations. The charged fixed-metric block above cannot supply the missing Einstein–FRW mode test. [Einstein–æther mode analysis](https://arxiv.org/abs/gr-qc/0402005) · [Earlier local $\alpha=2$ calculation](../../../../closure_2026_11_28/AEK1_aether_kinetic_law_frame/RESULT.md)
* **Earlier two-field routes.** WV1 V1 identifies the phase and frame; WV1 V2 and FLH1 separate them without supplying this wave force in the frame equation. SMF1 already introduced velocity alignment at quadratic order. Its action used a normalized relative velocity, a separate dust khronon, and phase-sensitive exchange preserving a diagonal symmetry. The present Cartesian projector and temporal compensator retain wave-only U(1), supply the calculated inertia, and allow independent transverse tilt. The divergence neutrality at a boundary with $P=0$ still holds. Neither that Gauss identity nor the known æther vacuum degeneracy is new here. The earlier two-clock braiding calculation concerns a different $X\Box\chi$ operator and likewise cautions against transferring a one-field constraint calculation. [WV1](../../../../closure_2026_11_10/WV1_wave_dust_split_charge/RESULT.md) · [FLH1](../../../../closure_2026_11_28/FLH1_field_law_cold_part_not_gathering/RESULT.md) · [SMF1](../../../../closure_2026_11_10/SMF1_smooth_frame_parent/RESULT.md) · [Two-clock braiding](../../../../qwen_claude_field_theory/closure_2026/clock_response_repair_2026/mond_braiding_completion/README.md)

Run `python3 -B check.py` in this directory. Ten symbolic checks and two independent frequency calculations compare the cubic in $\omega^2$ with the eigenvalues of the six-variable evolution system at 50 wavenumbers $10^{-3}$ to $10^4$ for each of two coupling choices. The largest relative discrepancy in squared frequency is below $7\times10^{-12}$. The matter example uses dimensionless values to separate the modes cleanly. The cosmological scale estimates use the archived physical densities independently of that example. The calculation also tests both D0 footings over 24 orders of magnitude in the positive charge coordinate and checks the signed second circular branch. [Script](check.py) · [Numerical results and input hashes](results.json)
