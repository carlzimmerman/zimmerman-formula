# Can the clock distinguish cosmic expansion from turnaround at equal density?

The project's TK1 action makes the clock respond to its local expansion \(\theta=\nabla_a n^a\), which is positive on the expanding cosmological background and zero at homogeneous turnaround. Its published-in-repository calculation found a stalled top-hat and a short-wave instability with polarization frozen. Restoring the adopted polarization at linear order reveals a **negative scalar kinetic term** over part of the approach to turnaround. The action distinguishes the two environments, but fails the requirement of healthy evolution between them. [TK1 action and criteria](../../../closure_2026_11_10/TK1_expansion_keyed_dust/FROZEN_CRITERIA.md) · [TK1 results and limitations](../../../closure_2026_11_10/TK1_expansion_keyed_dust/RESULT.md)

## Minimum required change at fixed density

At the stipulated turnaround density \(E_{\rm ta}=149.85E_0\), the original 234 kpc exclusion criterion requires \(M_{\rm ta}\le 2\pi/0.234=26.8512\ {\rm Mpc}^{-1}\). The expanding background passes through the same kinetic energy density in the frozen growth window, where it requires \(M_{\rm FRW}\ge630.957\ {\rm Mpc}^{-1}\). For any extension retaining these response-mass interpretations, \(M_{\rm FRW}/M_{\rm ta}\) must reach **23.4983** and \(M_{\rm FRW}^2/M_{\rm ta}^2\) must reach **552.168**. Preserving the actual D0 response at this density rather than the growth floor requires **84.188** in mass on either calibration. The density on this comparison is *energy*; the original KR1 implementation inverts the kinetic energy to obtain charge. A derivative-dependent extension may change the dispersion relation, in which case its physical growth and capture lengths must be calculated afresh. [DBI family result](DBI_FAMILY.md) · [Native KR1 target and D0 values](../../../closure_2026_11_08/KR1_running_k_mass/RESULT.md)

## What the expansion coupling changes

With \(K=4\pi G,\ c=1\), TK1 replaces the quadratic clock term by

\[
 F(Q,\theta)=\frac{A(\theta)(Q-1)^2}{2K},\quad
 A=M_f^2+\mu_0^2\frac{(\theta/\theta_0)^4}{[1+(\theta/\theta_0)^2]^2}.
\]

It uses \(\mu_0=30{,}000\ {\rm Mpc}^{-1},\ M_f=10^{-3}\ {\rm Mpc}^{-1},\ \theta_0=0.1H_0/c\). Variation gives the extra-sector current \(F_Qn^a+D^aF_\theta/Q\) and homogeneous energy \(e=QF_Q+\theta F_\theta-F\). The minimally coupled ordinary-matter action is unchanged. Setting the normal charge \(n_c=F_Q\) gives

\[
 e=n_c+\frac{Kn_c^2}{2A}\left(1+\frac{\theta A'}{A}\right).
\]

The expansion dependence consequently changes Friedmann evolution and scalar perturbations. TK1 found positive kinetic and gradient coefficients in its polarization-frozen expanding-FLRW test and met its specified cosmological Jeans line. It did not reproduce D0's full perturbation transfer functions. At zero expansion the finite floor leaves a large finite energy cost at fixed charge. Removing the floor makes that cost diverge. The original coupled homogeneous runs did not turn around by today at any of four target redshifts. That background result survives restoring **linear** polarization because homogeneous \(P=0\) remains an exact background solution.

## Polarization-restored kinetic test

On a homogeneous clock leaf \(P=\Pi=0\), \(W=K|P|^2/2+O(|P|^3)\) and the adopted blend has zero quadratic stiffness \(F_{\rm blend}''(0)=0\). The exact quadratic elimination of \(P\) in \(P\cdot D\ln N-W\) therefore adds \(+|D\delta\ln N|^2/(2K)\) to the action. This term modifies the lapse constraint at high wavenumber. The previous polarization-frozen \(k^4\) dispersion alone does not establish the resulting principal sign. [Source variational equations and dated blend adoption](../../../qwen_claude_field_theory/papers_2026/PAPER70_field_equations_closure_2026.tex)

Use proper background time, scalar curvature velocity \(z=\dot\zeta\), fractional lapse \(\alpha\), scalar shift-divergence variable \(B\) signed so that \(\delta\theta=3(z-H\alpha)+B\), and physical wavenumber \(k\). Set \(Y=z-H\alpha,\ U=K F_{\theta\theta},\ V=KQ F_{Q\theta},\ X=KQ^2F_{QQ}\). At \(\zeta=0\) the homogeneous flat-slice clock/gravity quadratic action, times \(2K\) and divided by the positive volume normalization, has kinetic block

\[
 -3Y^2-2YB+U(3Y+B)^2-2V\alpha(3Y+B)+(X+k^2)\alpha^2 .
\]

The negative and mixed \(Y,B\) terms come from \(K_{ij}K^{ij}-\theta^2\) in the Einstein action. Eliminating \(B\) gives \(a z^2+2b z\alpha+d\alpha^2\) with

\[
 a=3-1/U,\quad b=-3H-(V-H)/U,\quad
 d=k^2+X+3H^2-(V-H)^2/U .
\]

Eliminating \(\alpha\) gives \(a-b^2/d\). Thus any smooth background with **\(0<KF_{\theta\theta}<1/3\)** has negative high-frequency scalar kinetic energy relative to the positive tensor kinetic energy. The limit is \(3-1/U\). Curvature corrections to the scalar shift block on a curved homogeneous slice vanish in the local high-\(k\) limit. Ordinary scalar perturbations are held fixed in this block, as in TK1. Standard minimally coupled homogeneous perfect-fluid matter adds no competing leading high-frequency shift or lapse gradient on this subspace. This is a kinetic-sign test and assigns no instability growth time. It assumes the stated continuum action holds to sufficiently short lengths.

For \(s=\theta/\theta_0\), the second derivative of \(s^4/(1+s^2)^2\) is \(12s^2(1-s^2)/(1+s^2)^4\). It crosses from negative to positive when a charged expanding patch decreases through \(s=1\). By continuity it enters the interval above. More generally the same conclusion holds for a separable \(F=A(\theta)f(Q)\) along a regular crossing from \(A''\le0\) to \(A''>0\) with finite positive \(f(Q)\). Smoothing this inflection leaves the adverse interval. This argument does not exclude general nonseparable couplings or additional operators.

At the **first archived sampled sign change** on the \(z_{\rm ta}=2\) tracks, the following numbers follow from the action derivatives. The quoted wavelength is a sufficient bound from \(d>0\) in the **locally flat** kinetic block; it is distinct from the earlier TK1 gradient band.

| Calibration | Time before GR turnaround | \(K F_{\theta\theta}\) | Every shorter wavelength has negative kinetic coefficient in the local block |
|---|---:|---:|---:|
| Canonical | 19.54 Myr | \(3.892\times10^{-12}\) | 43.02 pc |
| Alternate | 19.32 Myr | \(4.484\times10^{-13}\) | 14.54 pc |

At 1 pc the dimensionless kinetic coefficients are \(-2.5711\times10^{11}\) and \(-2.2410\times10^{12}\). The symbolic check eliminates lapse and shift independently and recovers the earlier ADM kinetic coefficient when the polarization term is removed. [Check script](environment.py) · [Values and source hashes](environment_run/results.json)

## Other existing responses and a design restriction

* **A term linear in expansion.** For \(F=A(Q)+B(Q)\theta\) the problematic \(F_{\theta\theta}\) vanishes. But on homogeneous FLRW, \(J=A'+\theta B'\) and \(e=QJ-A\). Requiring exactly the same \(Q(a),J(a),e(a)\) as a specified pure \(F_0(Q)\) fixes \(A=F_0\) throughout its sampled \(Q\) interval, then \(\theta B'=0\). For an expanding background \(B\) is constant and \(B\theta\) integrates to a boundary term there. A braiding theory with a different homogeneous clock calibration, extra fields, or an altered perturbation sector has other freedom. The project's log-braiding exploration uses a different rolling vacuum branch. [Existing braiding calculation](../../../sol61_push/puzzle_32pi/dynamical_sector_2026_10_06/cuscuton/log_braiding_extension/REPORT.md)
* **Shear or electric Weyl curvature.** A uniform isotropic closed-FLRW patch at turnaround and the expanding flat-FLRW solution both have \(\sigma_{ij}=E_{ij}=0\), including at the same kinetic density. Thus these scalars alone cannot distinguish the very patch in KR1's frozen test. The archived quartic shear term vanishes through quadratic perturbation order on FLRW, but also vanishes in isotropic contraction. TDK1's Weyl-keyed kinetic action distinguishes many anisotropic wells and independently fails its tested cosmological perturbation and charge-supply gates. Its higher-derivative health depends on its covariant completion. [Quartic shear variation](../../../astra_goal_2026_11_03/P4/AZ4_quartic_shear/DERIVATION.md) · [TDK1, including spatial-curvature-tensor variant](../../../closure_2026_11_24/TDK1_tidal_keyed_stiffness/RESULT.md)
* **Intrinsic scalar curvature.** In a flat FLRW universe \({}^{(3)}R=0\), whereas an isotropic closed patch with \(\theta=0\) can have \({}^{(3)}R>0\). This is a genuine local distinction without a prescribed radius. A correction vanishing through second variation on the flat background would preserve its background and linear operator there. That condition alone supplies neither the required factor 23.50 nor a stable curved-patch evolution. The project's existing spatial-curvature example \(V({}^{(3)}R)={}^{(3)}R-\ell^2({}^{(3)}R)^2\) modifies the gravitational gradient sector and loses its tensor principal sign at \({}^{(3)}R>1/(2\ell^2)\); it does not provide a verified kinetic-response switch. [AZ29 curved tensor gate](../../../astra_goal_2026_11_03/P3/AZ29_curved_tensor_gate/RESULT.md)

The expansion response supplies a concrete veto on a tested action. The equal-density contrast, quadratic perturbation check and curved-patch health test remain separate requirements for a future extension. No new action or rank condition is adopted here.
