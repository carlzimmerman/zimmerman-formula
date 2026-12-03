# Self-consistent primary spectra on the orientation-even adiabatic branch

For a clean checkout, download the authors' **classy-3.3.4.0.tar.gz**, then run `python3 -B restore_class.py /path/to/classy-3.3.4.0.tar.gz` here before running the spectrum driver. The helper checks the published SHA-256 and restores the 114 C build inputs to the expected mirror path. An existing tree is checked in place. Both a native and a patched executable built from a new extraction reproduced every saved TT, EE and TE value in the canonical refined dust and $10^{-18}$ eV control arrays. [Official source release](https://pypi.org/project/classy/3.3.4.0/#files) · [Source verification](restore_class.py)

A private CLASS build propagates the modified cold density, velocity, polarization and independent frame tilt in the same scalar Einstein system as the photon, baryon and neutrino hierarchies. Its **unlensed primary** TT, TE and EE spectra extend through $\ell=2500$. These are conditional spectra on the specified adiabatic, circular late-time branch, with the archived F1A parameters held fixed. No measured sky spectrum was fitted in this calculation. [Einstein sources](../RESULT.md) · [CLASS method](https://arxiv.org/abs/1104.2932)

## Closure and initial conditions

Put $\rho=E_D(I)$, $q=E_D'(I)$, $I=I_0/a^3$, $h_c=\rho+p=qI$, $w=p/\rho$ and $c_a^2=d p/d\rho=I q_I/q$. Here $I$ in the background energy is the archive's $2K$-normalized charge. The physical polarization density below uses the correspondingly physical $h_c$. The dimensionless ratios are independent of this normalization. The present fitted $\omega_c$ fixes conserved rest charge. We give CLASS $\omega_{c,\mathrm{energy}}=\omega_c E_D(I_0)/I_0$, evolve its density as $E_D(I)$, contribute $p$ to the homogeneous pressure, and supply $d p/d\ln a=-3h_c c_a^2$. Flatness determines the cosmological constant for each run. The plain dust reference takes $\omega_c$ at face value. Thus a held-helium comparison includes the small background energy difference, as well as any change in perturbed stress. There is no refit of $H_0$, $\omega_b$, the primordial parameters or optical depth.

Use conformal time, $\mathcal H=aH$, comoving wavenumber $k$, $\delta=\delta\rho/\rho$, $\theta=i\mathbf k\cdot\mathbf v_{\rm energy}$, $x=D_iP_i/h_c$, and $t=i\mathbf k\cdot(\mathbf v_{\rm frame}-\mathbf v_{\rm energy})$. On eliminating the algebraic radial field ($m\to\infty$), the dark energy flux is $-I D_i\chi$, the polarization density is $h_cx$, and $\delta p=c_a^2(\delta\rho-h_c x)$. This relation is gauge-covariant because the background is barotropic and $P=0$ on FLRW. The longitudinal frame response follows from its own two equations. Writing $\pi=\delta p/\rho$, the implementation uses
$$
\begin{aligned}
\delta'&=-(1+w)(\theta-3\Psi')-3\mathcal H(\pi-w\delta),\\
\theta'&=-\mathcal H(1-3c_a^2)\theta+k^2\Phi+k^2\pi/(1+w),\\
x'&=-dt+3\mathcal H c_a^2 x,\qquad d=\epsilon\alpha,\\
t'&=-\mathcal Ht+4\pi G a^2 h_c x-3\mathcal H c_a^2\theta-k^2\pi/(1+w).
\end{aligned}
$$
The last source $+4\pi Ga^2h_c x$ comes from the vector's acceleration; the common lapse force cancels in the difference of its Euler equation and the dark matter momentum equation. The stress summed by CLASS gets $\rho\delta$, $h_c\theta$ and $\rho\pi$, with zero dark shear. The resulting metric perturbs all evolving species, whose stress feeds back on that metric. All four equations are active during integration and their state is preserved across CLASS approximation switches. Both new gauge-invariant relative variables start at zero on ordinary adiabatic initial data.

For the finite-mass run set $e=YV''/q^2$, $A=1-2\alpha e$, $T=1+2\alpha$, $B=T e A+A^2$ and $v=k^2/(4a^2m^2q^2)$. The local radial susceptibility gives $c_*^2-c_a^2=vA^2/[B(B+Tv)]$. Extend the leading, slowly varying subhorizon pressure into the energy-rest-frame fluid closure
$$
\pi=c_a^2 r + W(a)(c_*^2-c_a^2)[r+3\mathcal H(1+w)\theta/k^2],\qquad r=\delta-(1+w)x .
$$
The bracket is the dark comoving density with the gauge-invariant polarization density removed. Subtracting the background pressure gauge transformation leaves $c_a^2r$ in the algebraic limit. This is an explicitly declared finite-mass approximation. It drops the free radial mode and time-derivative terms in the radial propagator, including terms of order $H^2/m^2$ on a matched adiabatic amplitude. It identifies energy velocity with phase velocity at this order. The superhorizon finite-mass response has not been derived beyond this rest-frame extension. The infinite-mass barotropic and independent-frame equations above do not need a subhorizon approximation. [Radial susceptibility](../../gravity/RESULT.md) · [Rest-frame pressure convention](https://arxiv.org/abs/astro-ph/9801234)

$W$ is zero before $a_i=1/(1+z_i)$, equals $3u^2-2u^3$ for $u=\ln(a/a_i)/\ln2$ between zero and one, then equals one. The nominal $z_i=3400$ and alternate $z_i=30000$ vary the finite-mass prescription only. The pre-window cold background and initial perturbations use adiabatic D0 extrapolation. A rapidly varying radial background through nuclear burning was not inserted into the CLASS Friedmann/perturbation solve. Its nuclear yield enters separately as the fixed helium mass fraction at recombination. This leaves the pre-window expansion, possible radial or frame isocurvature, and the complete finite-mass Boltzmann treatment conditional. [Nuclear histories](../../../cosmology/nuclei/results.json)

## Numerical conventions

Use the two archive F1A footings separately, massless neutrinos with $N_{\rm ur}=3.046$, $T_{\rm CMB}=2.7255$ K, the same atomic recombination model in paired runs, and unlensed scalar spectra. The helium reference is the zero-extra-expansion result of the *same* nuclear network, not a separate observational fit. The own-helium cases take the mass fraction calculated by that network for their respective mass and footing. The archived default and refined settings are in the numerical JSON. Refinement changes the perturbation tolerance from $10^{-5}$ to $2\times10^{-7}$, halves the short-wavelength $k$ step and halves the linear multipole interpolation step.

We compare $D_\ell=\ell(\ell+1)C_\ell/(2\pi)$. TT and EE residuals divide by their respective reference spectrum. The TE residual divides by $\sqrt{D_\ell^{TT}D_\ell^{EE}}$ to stay finite at its sign changes. The optional covariance-weighted distance uses $\sum_\ell(2\ell+1)\mathrm{tr}[(C_{\ell,0}^{-1}\Delta C_\ell)^2]/2$ under a square root for a noise-free, full-sky, fixed-parameter comparison. It is not a data likelihood or exclusion significance.

## Primary spectra and controls

The refined fixed-parameter results use separate network helium abundances for each mass. Percentages in the third through fifth columns are maxima over $2\le\ell\le2500$ and need not occur at the same multipole.

| Canonical mass (eV) | $Y_{\rm He}$ | TT max change | EE max change | Normalized TE max change | Ideal covariance distance |
|---|---:|---:|---:|---:|---:|
| Wave-free D0, reference helium | 0.2468242 | 0.0272% | 0.0508% | 0.0308% | 0.660 |
| $10^{-20}$ | 0.3310703 | 13.5631% | 17.8057% | 5.8583% | 221.19 |
| $3\times10^{-19}$ | 0.2478628 | 0.1659% | 0.2102% | 0.0646% | 2.70 |
| $10^{-18}$ | 0.2469991 | 0.0471% | 0.0623% | 0.0286% | 0.758 |

The original $10^{-20}$ eV history substantially changes recombination through its helium yield. A separate dust run with that same high helium reduces the default-grid discrepancy to 0.0275% TT, 0.0502% EE and 0.0308% normalized TE. The pressure term at common reference helium is numerically unresolved at this mass. Its default-grid maximum TT difference from the infinite-mass branch is $9.84\times10^{-6}$ fractionally; that maximum falls to $3.6\times10^{-7}$ on the refined pair. Moving the transition from $z_i=3400$ to $30000$ changes default-grid TT by at most $6.81\times10^{-6}$. These integration-level differences should not be interpreted as a detection of wave pressure. The deliberately light $10^{-26}$ eV control at the same reference helium gives resolved changes of 2.075% TT, 3.993% EE and 1.729% normalized TE compared with the wave-free calculation. That control tests sensitivity of the implementation; it is not an early-universe witness.

On the alternate footing, the corresponding refined own-helium changes are 13.563% / 17.807% / 5.861% at $10^{-20}$ eV; 0.1654% / 0.2098% / 0.0642% at $3\times10^{-19}$ eV; and 0.0484% / 0.0779% / 0.0289% at $10^{-18}$ eV (TT / EE / normalized TE). Differential precision matters for the small effects. For example the alternate $10^{-18}$ eV maximum EE change was 0.327% on the default grid and 0.0779% after refinement. Canonical refined RMS changes at that mass are 0.0221% TT, 0.0235% EE and 0.0116% normalized TE. These are fixed-parameter comparisons under the stated closure; they provide neither a posterior constraint nor evidence for a uniquely selected mass.

![Canonical primary scalar spectra and residuals](primary.png)

## Reproduction

Run `python3 -B run.py` in this directory. The driver copies the archived CLASS sources into **two independent temporary build trees**, compiles one native executable, applies the five-file patch only to the second tree, and compiles again. Separate object directories matter because the two builds use different structure layouts. The 20 canonical and 15 alternate configurations include a disabled extension and same-dimension passive dust control. Both reproduce all three native spectra exactly at the precision CLASS writes, on both footings. Initial relative tilt and polarization vanish, and the passive control keeps the two extra ODE variables live with zero forcing. No binary or object is written into the source checkout.

The archive has one array per configuration with columns TT, EE and TE in native dimensionless $D_\ell$ units, and a common integer `ell` array. For example, `canonical_own18_tight` contains the canonical $10^{-18}$ eV case on the refined grid with its own helium. The numerical JSON records the masses, helium values, switch epochs, comparisons, compiler and hashes. Run `python3 -B plot.py` to regenerate the figure. [CLASS patch](class.patch) · [Build and analysis](run.py) · [Numerical summary](results.json) · [Full spectra](spectra.npz) · [Figure script](plot.py)
