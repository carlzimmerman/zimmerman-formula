# A constant wave mass weakens cosmological growth before it weakens the 234 kpc turnaround mode

For the proposed dynamical amplitude on the positive D0 branch, the native Form B polarization substantially changes the Jeans calculation. Cold self-gravity remains attractive at every finite wavenumber on the slow subhorizon branch. Its attenuation can still be measured. Reducing the squared self-growth rate to one half on the 234 kpc turnaround mode requires a canonical mass at most **1.3253 × 10⁻²⁴ eV**. Retaining one half at the four wavelengths and epochs used by WV1 requires at least **7.5539 × 10⁻²³ eV**, a factor of **57.0** larger. A separate matter-transfer calculation gives a **41.9-fold** gap using the archived 10% tolerance for projected matter power and matched CLASS baryon and cold initial transfers at redshift 100. Both footings give the same conclusion. These are conditional incompatibilities for specified observables of a modified action. They do not specify the mass actually captured by a nonlinear patch. [Numerical output](results.json) · [KR1 turnaround definition](../../../../closure_2026_11_08/KR1_running_k_mass/FROZEN_CRITERIA.md) · [WV1 wavelength definition](../../../../closure_2026_11_10/WV1_wave_dust_split_charge/FROZEN_CRITERIA.md)

## Two modes and the native polarization

Use units with \(c=\hbar=1\) and \(K=4\pi G\). Give the independent amplitude \(f=\sqrt{Y}\) the covariant derivative term \(-(\nabla f)^2/(2m^2)\) inside the scalar Lagrangian with overall factor \(1/(2K)\). Its remaining terms are \(YQ^2/2-V(Y)\). On a uniform circular solution let \(I=YQ={\cal K}'(Q)>0\), \(\chi_0={\cal K}''(Q)\), \(M^2=Q^2\chi_0/2\). D0 gives \(V'=Q^2/2\) and \(V''=Q^2/(\chi_0-Y)>0\). The algebraic wave-free limit follows from eliminating \(Y\), and the finite-mass action adds independent radial initial data. [Potential and branch derivation](../covariant/RESULT.md) · [Blanchet and Skordis, Eqs. 87–89](https://arxiv.org/html/2404.06584v2#S4.SS3.SSS3)

On a locally fixed flat metric write \(\tau=Qt+\sigma,\ Y=\bar Y+y\) and use \(Y\) below for the background value. The linear polarization equation E2 gives \(K P_i=-\partial_i\dot\sigma/Q\). The adopted stiffness has \(F''(0)=0\) and the quadratic polarization potential is \(K P^2/2\). Eliminating \(P\) gives the following quadratic Lagrangian after removing the common \(1/(2K)\).

\[
 L_2=\tfrac12Y(\dot\sigma^2-|\nabla\sigma|^2)
 +Qy\dot\sigma-\tfrac12V''y^2+
 (\dot y^2-|\nabla y|^2)/(8m^2Y)+|\nabla\dot\sigma|^2/Q^2 .
\]

For physical wavenumber \(p\), set \(B=4m^2YQ^2,\ \eta=4m^2YV''\). Both fixed-metric squared frequencies are roots of

\[
 [(Y+2p^2/Q^2)\omega^2-Yp^2](\omega^2-p^2-\eta)-B\omega^2=0.
\]

The kinetic and static gradient/potential quadratic forms are positive at \(p>0\). The roots are real and positive, with a zero-frequency phase at \(p=0\) and a radial gap \(2m\sqrt{Q^2+YV''}\). The large-\(p\) fixed-metric limits are \(\omega_+/p\to1\) and \(\omega_-^2\to YQ^2/2\). A bare Schrödinger amplitude supplies the familiar \(p^4/(4m^2Q^2)\) pressure contribution in its cold nonrelativistic limit. Extending that unscreened quartic to arbitrary \(p\) omits the final term in \(L_2\). Fixed-metric frequencies describe the phase and amplitude response on a prescribed metric. A nonzero homogeneous density requires allowing the metric and cosmological expansion to respond when computing physical gravitational growth. [Native E2, E3 and stress](../../../../qwen_claude_field_theory/papers_2026/PAPER70_field_equations_closure_2026.tex) · [Related flat FLRW sound-speed derivation, Eqs. 69–75](https://arxiv.org/html/2404.06584v2#S4.SS2)

## Gravitating response on the slow branch

Freeze the uniform coefficients of a weakly curved, subhorizon patch and keep Newtonian scalar gravity. In Newtonian gauge \(\delta Q=\dot\sigma-Q\Phi\). The radial amplitude equation and full shift-density equation E3 give

\[
 (p^2+\eta-\omega^2)y=4m^2YQ\,\delta Q,\qquad
 \delta J=(\chi_\omega+D)\delta Q,\quad
 D=2p^2/Q^2,\quad \chi_\omega=Y+B/(p^2+\eta-\omega^2).
\]

Here \(\delta J\) measures the full cold charge in units of \(2K\). The term \(D\delta Q\) comes from \(2K\,\mathrm{div}\,P/Q\). At this order \(2K\delta\rho_c=Q\delta J\), and \(\delta_c=\delta J/I\). For a clock-only overdensity, the continuity, Euler and Poisson equations imply \(\ddot\delta_c=g\delta_c-p^2\delta Q/Q\), \(g=QI/2\). Thus

\[
 {\omega^2\over g}=-{\chi_\omega\over\chi_\omega+D}.
\]

For \(p>0\), setting \(s=-\omega^2\) makes the left side of \(s=g\chi_{-s}/(\chi_{-s}+D)\) strictly increasing and the right side positive and decreasing, with the subscript here indicating evaluation at \(\omega^2=-s\). There is one growing frozen root \(0<s<g\). For wavelengths with \(|\omega|,H\ll p\) use

\[
 {\cal F}(p,I,m)={\chi_*\over\chi_*+D},\qquad
 \chi_*=Y+{4m^2YQ^2\over p^2+4m^2YV''}.
\]

This is the retained fraction of the *squared* cold self-growth rate. At one half, the rate is \(1/\sqrt{2}\) times its pressureless value. For a given \(p\), \({\cal F}\) increases strictly with \(m\) and approaches \(M^2/(M^2+p^2)\). In the cold wave-dominated regime it approaches \([1+p^4/(2m^2YQ^4)]^{-1}\) when the direct \(Y\) contribution to \(\chi_*\) is also negligible. The latter reproduces WV1 V1's polarized off-branch limit. E2 changes the zero of the standard Schrödinger–Poisson dispersion into attenuation of this growing mode. [WV1 dispersion and spherical simulations](../../../../closure_2026_11_10/WV1_wave_dust_split_charge/RESULT.md) · [Independent native wave-free two-fluid check](../../mixed_evolution/RESULT.md)

At fixed \(p\) the half-response mass follows by inversion. Write \(U=2p^2/Q^2-Y\). In the domain \(U>0,\ Q^2>UV''\), all entries below satisfy

\[
 m_{1/2}^2={p^2 U\over 4Y(Q^2-UV'')}.
\]

Keeping the frozen frequency in the radial equation replaces the numerator's \(p^2\) with \(p^2+g/2\). It shifts the recombination mass by \(5.4\times10^{-8}\) relative and the turnaround mass by \(1.1\times10^{-9}\). This check assesses the slow-mode denominator. It does not integrate photons, horizon-scale metric perturbations or the high-frequency radial initial mode.

## The archived cuts in common physical units

We solve \(E_D(I_t)=149.85E_D(I_0)\) and use \(p_t=2\pi/(0.234\,{\rm Mpc})=26.8512\,{\rm Mpc}^{-1}\). Canonical \(I_t/I_0=149.84977\) and \(M(I_t)=2260.55\,{\rm Mpc}^{-1}\). The archived wavelength is placed at a local half-response only to compare its actual linear response across the two backgrounds. With pressureless baryons added, absorption and virial capture are nonlinear questions.

| Half-response test | Canonical mass, eV | Alternate mass, eV | Canonical fraction at the turnaround maximum mass |
|---|---:|---:|---:|
| Turnaround, upper limit | 1.32528 × 10⁻²⁴ | 1.32555 × 10⁻²⁴ | 0.500000 |
| WV1 comoving wavelength at z=3, lower limit | 4.58543 × 10⁻²⁴ | 4.58525 × 10⁻²⁴ | 0.077361 |
| Same at z=10 | 7.58853 × 10⁻²⁴ | 7.58825 × 10⁻²⁴ | 0.029598 |
| Same at z=100 | 2.29944 × 10⁻²³ | 2.29935 × 10⁻²³ | 0.003311 |
| Same at z=1089 | 7.55394 × 10⁻²³ | 7.55366 × 10⁻²³ | 0.000308 |

The disagreement already follows analytically from the \(z=3\) row. Let \(u=s/g\) and write the frequency-dependent susceptibility as \(W=Q^2\chi_{\omega}\) evaluated at \(\omega^2=-ug\). It can be rearranged exactly within the frozen slow-gravity equations as

\[
 W=QI+\left[\frac{p^2}{4m^2IQ^3}+\frac{u}{8m^2Q^2}
       +\frac{1}{Q(Q\chi_0-I)}\right]^{-1},\qquad
 u=\frac{W}{W+2p^2}.
\]

DBI has \(dQ/dI=1/\chi_0>0\), \(d\chi_0/dI\ge0\) and \(Q\chi_0-I>0\). In particular \(d(Q\chi_0-I)/dI=Q\,d\chi_0/dI\ge0\). At fixed \(p,u\) the right side of the fixed-point equation increases with density. At fixed \(I,u\) it decreases with wavenumber, while at fixed \(I,p\) it decreases with \(u\). Its unique physical solution therefore increases with \(I\) and decreases with \(p\). At \(z=3\), \(I=64I_0<I_t\) and \(p=40.34/{\rm Mpc}>p_t\), hence \(u(z=3,p_{\rm WV1})<u(I_t,p_t)\) for every constant positive \(m\). A requirement of at least one half on the first mode and at most one half on the second is impossible. This ordering applies to any positive-branch DBI parameters satisfying the stated density and wavenumber ordering. Its interpretation as a local rate assumes a slowly varying background and subhorizon slow perturbations.

WV1's comoving wavelength is \(0.42/h\) Mpc. It uses the native V1 dispersion on its linear off branch and calibrates the comoving wave cutoff in a pure-wave action. Its archived recombination masses were \(7.55592\) and \(7.55448\) in units of \(10^{-23}\) eV, using its original background and pure-wave convention. With the D0 potential and the F1A footings the differences are below 0.03%. At the recombination lower mass, the present test retains **0.999551** of squared self-growth on the turnaround mode and places its half-response at \(p=202.32/{\rm Mpc}\), a 31.1 kpc wavelength. [WV1 numerical limits](../../../../closure_2026_11_10/WV1_wave_dust_split_charge/wv1_s1s2.json) · [D0 and F1A inputs](../../../../closure_2026_11_08/KR1_running_k_mass/kr1.py)

KR1's literal R2 gate required the *algebraic DBI coefficient* \(M\ge630.957/{\rm Mpc}\) over its redshift interval. The same historical GC criterion compared \(2\pi/M\) with the halo length. D0 already violates that coefficient pair at equal kinetic density. The finite-mass wave changes the response at fixed \(M\). The earlier CK4 growth propagator inserted \(g\,p^2/M^2\) for the pressure term, while the native wave-free linear limit inserts \(g\,p^2/(M^2+p^2)\). These agree at small \(p/M\). In particular, treating the fitted historical 630.957 as a newly measured half-growth frequency would give a different test. The calculations above and below use the new equations. [KR1 frozen criteria](../../../../closure_2026_11_08/KR1_running_k_mass/FROZEN_CRITERIA.md) · [Archived CK4 integrator and matter projection](../../../../closure_2026_11_07/CK4_kicked_carrier_cosmology/ck4.py)

## Propagating ordinary matter and full shift charge

Let primes denote \(d/d\ln a\), \(L=2+H'/H\), and \(g_b=4\pi G\bar\rho_b\). Use each F1A flat background with radiation, the exact D0 gravitational background density, baryons and a cosmological constant. On the adiabatic radial branch, to leading order in cold pressure, \(H/p\), and radial background corrections,

\[
 D_b''+L D_b'=(g_bD_b+gD_c)/H^2,\qquad
 D_c''+L D_c'=(g_bD_b+g{\cal F}D_c)/H^2 .
\]

The baryon force contains the full cold gravitational density. The clock acceleration also contains its own pressure-gradient term, which removes part of the cold self-gravity. Baryon forcing in the clock equation survives even as \({\cal F}\to0\). The frozen two-fluid growing eigenvalue in that limit is \((g_b+\sqrt{g_b^2+4g_bg})/2\). For a cold-to-baryon ratio of 5.41 this is about **44.9%** of \(g_b+g\) in squared-rate units. Thus even strong suppression of isolated self-growth leaves ordinary-matter-driven growth available.

For the primary matched initial data at \(z=100\), CLASS supplies the ordinary baryon and CDM Newtonian-gauge contrasts with their separate logarithmic time derivatives. The cold-to-baryon density ratio of the perturbations varies by scale, with \(D_b/D_c=0.637\) to \(0.792\) across the grid. Use these same seeds in the wave and dust integrations, where the initial CDM contrast is assigned to the *full* clock charge. The heavy radial mode has no independent excitation. To obtain projected power, multiply the CLASS adiabatic dust linear power by the square of the computed total matter transfer ratio, using the same pressureless reference evolution in both. Apply CK4's \(P_{1\rm D}\propto\int_{k_\parallel}^{50h/{\rm Mpc}}kP(k)\,dk\), 60 logarithmic wavenumbers, 11 line-of-sight bins \(0.2\)–\(2h/{\rm Mpc}\) at \(z=2,3,4\), and its 10% diagnostic tolerance. This uses each F1A footing's spectrum. The baryons are pressureless after launch, and radiation enters the background only. The calculation isolates post-launch gravitational transport. It does not use a Lyα flux likelihood or determine the primordial CMB transfer of the modified action. [F1A footings](../../../../closure_2026_11_07/F1A_primary_cmb_audit/f1a.json) · [Implementation](growth.py)

| z=100 matched-seed projection | Canonical | Alternate |
|---|---:|---:|
| Min–max projected power fraction at turnaround upper mass | 0.36000–0.79706 | 0.36001–0.79706 |
| Minimum mass for ≥0.90 in every projected bin | 5.55787 × 10⁻²³ eV | 5.55841 × 10⁻²³ eV |
| Ratio to turnaround upper mass | 41.937 | 41.933 |

For independent positive equal seeds \(D_b=D_c=D'_b=D'_c=1\), a \(z=100\) launch gives projected power fractions 0.3664–0.7996 at the canonical turnaround mass. At \(z=3\) its *three-dimensional total matter density transfer* relative to dust is 0.99763, 0.85458, 0.54993, 0.31142 at \(k=1,3,5,10\,h/{\rm Mpc}\), respectively. The wave-free D0 projection spans 0.99926–0.99999 on the same late-time test. Moving the equal-seed launch to \(z=30\) still yields 0.5442–0.8706 at the turnaround maximum. Extending it to \(z=1089\) gives 0.1168–0.6790, with a stronger dependence on omitted radiation and recombination perturbations. Both mode systems have nonnegative off-diagonal evolution coefficients and positive initial data. Since \({\cal F}\) increases with \(m\), the trial growth and positive projected weights increase with \(m\) for these fixed background and seed choices. Smaller masses on this adiabatic branch cannot raise the displayed power ratios.

The dust reference propagated from the CLASS seed reproduces the independent late-time CLASS matter transfers to 0.22% over the modes and redshifts used. Doubling the projection grid from 60 to 120 wavenumbers changes the canonical extremal power fractions at the turnaround mass from 0.3600–0.7971 to 0.3700–0.7976. The 60-point rows above follow the archived grid.

## A baryon seed on the contracting patch

As a finite-time test, initialize a homogeneous closed D0 matter patch at \(H=0\) with \(I_t\) from the turnaround energy criterion and ordinary rest-energy density \(8\pi G\rho_{b,t}=I_t/5.41\). Normalize \(a_t=1\) and put \(\kappa=[\Lambda+E_D(I_t)+8\pi G\rho_{b,t}]/3\). Advance \(\dot H=\kappa/a^2-g-g_b\) and the cosmic-time version of the two growth equations above. The regular scalar harmonic nearest 234 kpc has \(p^2=\kappa\ell(\ell+2)/a^2\), \(\ell=17245\) and canonical initial wavelength 233.9976 kpc. This is a weak-field, short-wavelength calculation on a closed background. At launch \(\kappa/p^2<4\times10^{-9}\). Initial contrasts specify linear transfer coefficients per infinitesimal seed and both initial velocity divergences vanish.

| Canonical full clock contrast at +1 Gyr | Baryon-only seed, zero initial clock contrast | Common unit initial contrast |
|---|---:|---:|
| Pressureless control | 0.02892726 | 1.185451 |
| Wave-free D0 | 0.02892717 | 1.185430 |
| Turnaround maximum mass | 0.02856429 | 1.105833 |
| Recombination minimum mass | 0.02892694 | 1.185380 |
| Comparison with clock self-gravity removed entirely | 0.02821311 | 1.028920 |

At +1 Gyr the background has contracted to \(a=0.94439\). The baryon-induced clock transfer retains **98.75%** of its pressureless value at the half-self-growth mass, and **99.9989%** at the cosmic minimum mass. Setting the clock self-gravity coefficient to zero throughout gives a positive comparison system and a 97.53% floor for the induced clock response in this interval, for all nonnegative \({\cal F}\). The baryons gravitate and respond in every row. Only the self-attraction term in the clock Euler equation is removed in the comparison. This calculation measures short-wavelength density transfer before appreciable patch collapse. It supplies neither a nonlinear accreted mass nor a post-crossing retention fraction. [Time histories and homogeneous constraint residual](results.json)

## Domain, halo scale and reproducibility

At the canonical turnaround upper mass, \(m=2.0724\times10^5/{\rm Mpc}\), the reduced Compton length is 4.825 pc. At the recombination test wavelength \(p/m=0.0530\), \(H/m=2.52\times10^{-5}\). With the spherical run's 234 kpc length unit and 143.784 km/s velocity unit, \(\epsilon=1/(mRv)\) is 0.042995 at this mass, corresponding to de Broglie wavelength \(2\pi/(mv)=63.21\) kpc. At the cosmic lower mass the same values are 0.00075432 and 1.109 kpc. The radial gap is retained in the fixed-metric dispersion, and the slow-mode calculation has \(|\omega|/p\ll1\). Initial excitation of the second mode, behavior near wave nodes, and a relativistic early-time background require additional evolution. In particular, on the unmodified D0 history \(H=m\) near \(z=3.09\times10^5\) at the turnaround mass, and the archived 0.1 MeV BBN epoch would have \(H/m=1.89\times10^6\). The homogeneous radial kinetic energy of a dust-tracking amplitude scales relative to rest energy as \(H^2/m^2\). Inheriting D0's BBN result for a finite-mass wave would require a separate homogeneous solution and suitable initial data.

The spherical wave tests independently measure what the charge and the classical stream count do at these length scales. Neither the smooth linear dispersion, the constant mass nor the turnover in growth picks a third classical boundary. [Spherical experiment](../sphere/sphere.py) · [Scope of the wave completion](../CONTRACT.md)

Replay from this directory with `python3 -B growth.py /tmp/wave-growth.json`. The script uses SciPy and the archived CPython 3.9 CLASS extension, records SHA-256 hashes of inputs and its source, and independently substitutes the fixed-metric roots and the half-response masses into their defining equations. The maximum normalized determinant residual is below \(3\times10^{-16}\). Tightening the ODE tolerance changes the matter transfer by less than \(2.5\times10^{-10}\) relative. All curves and both sets of initial data are in the output. [Code](growth.py) · [Numerical controls](results.json)
